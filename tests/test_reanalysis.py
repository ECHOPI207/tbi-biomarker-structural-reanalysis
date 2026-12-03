"""Tests for the TBI biomarker structural reanalysis.

Run after `python run_all.py`:  pytest tests/ -q
"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from Bio import SeqIO

from common import DATA, PROTEINS, RESULTS
import secondary_structure
import sasa
import tmalign


def read_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def test_sequence_lengths():
    seqs = {r.id.split("|")[0]: str(r.seq)
            for r in SeqIO.parse(DATA / "sequences.fasta", "fasta")}
    assert len(seqs["GFAP"]) == 432
    assert len(seqs["S100B"]) == 92
    assert len(seqs["UCHL1"]) == 223


def test_uchl1_catalytic_triad():
    seqs = {r.id.split("|")[0]: str(r.seq)
            for r in SeqIO.parse(DATA / "sequences.fasta", "fasta")}
    seq = seqs["UCHL1"]
    assert seq[89] == "C" and seq[160] == "H" and seq[175] == "D"


def test_ss_fractions_sum_to_100():
    for row in read_csv(RESULTS / "secondary_structure_summary.csv"):
        total = float(row["helix_pct"]) + float(row["strand_pct"]) + float(row["coil_pct"])
        assert abs(total - 100.0) < 0.1


def test_ss_assignment_deterministic():
    s1, _ = secondary_structure.analyse("S100B", "P04271")
    s2, _ = secondary_structure.analyse("S100B", "P04271")
    assert s1 == s2


def test_sasa_non_negative_and_bounded():
    for row in read_csv(RESULTS / "sasa_per_residue.csv"):
        assert float(row["sasa"]) >= 0
        assert 0 <= float(row["rsasa"]) <= 1.5


def test_buried_fraction_monotonic_in_threshold():
    for row in read_csv(RESULTS / "sasa_summary.csv"):
        assert float(row["buried_pct_0.20"]) <= float(row["buried_pct_0.25"]) \
            <= float(row["buried_pct_0.30"])


def test_tm_self_is_one():
    for row in read_csv(RESULTS / "tm_score_matrix.csv"):
        if row["protein_a"] == row["protein_b"]:
            assert float(row["tm_score_norm_a"]) == 1.0
            assert float(row["rmsd"]) == 0.0


def test_tm_cross_protein_below_fold_threshold():
    # Different folds: all cross-protein TM-scores (both normalizations
    # averaged per pair) should be < 0.5.
    for row in read_csv(RESULTS / "tm_score_matrix.csv"):
        if row["protein_a"] != row["protein_b"]:
            assert float(row["tm_score_norm_a"]) < 0.5
            assert float(row["tm_score_norm_b"]) < 0.5


def test_entropy_bounds():
    for row in read_csv(RESULTS / "conservation_per_residue.csv"):
        h = float(row["entropy_bits"])
        assert -1e-9 <= h <= 4.33  # log2(20) = 4.32 max for 20 amino acids


def test_domain_hits_nonempty_and_thesis_domains_present():
    rows = read_csv(RESULTS / "domain_hits.csv")
    for name in PROTEINS:
        assert any(r["protein"] == name for r in rows)
    found = {(r["protein"], r["accession"]) for r in rows if r["in_thesis"] == "True"}
    assert ("GFAP", "PF00038") in found and ("GFAP", "PF04732") in found
    assert ("S100B", "cd05027") in found
    assert ("UCHL1", "cd09616") in found


def test_string_gfap_s100b_edge_exists():
    rows = read_csv(RESULTS / "string_network.csv")
    pair = [r for r in rows if {r["preferredName_A"], r["preferredName_B"]} == {"GFAP", "S100B"}]
    assert len(pair) == 1
    assert 0.4 < float(pair[0]["score"]) <= 1.0


def test_comparison_table_complete():
    rows = read_csv(RESULTS / "comparison_table.csv")
    metrics = [r["metric"] for r in rows]
    for name in PROTEINS:
        assert f"{name} helix %" in metrics
        assert f"{name} buried % (rSASA<0.25)" in metrics
        assert f"{name} thesis domains recovered" in metrics
    assert "STRING GFAP-S100B combined score" in metrics
    assert "UCHL-1 catalytic triad residues (90/161/176)" in metrics
    assert len(rows) >= 25


def test_thesis_model_ranking_alphafold_first():
    rows = read_csv(RESULTS / "thesis_predictor_ranking.csv")
    for prot in ("GFAP", "S100B", "UCHL1"):
        sub = [r for r in rows if r["protein"] == prot]
        assert sub, prot
        assert sub[0]["predictor"] == "alphafold"
        for r in sub:
            assert 0 <= float(r["median_tm_vs_afdb"]) <= 1.0


def test_thesis_model_scores_coverage():
    rows = read_csv(RESULTS / "thesis_model_scores.csv")
    from collections import Counter
    counts = Counter(r["protein"] for r in rows)
    assert counts["GFAP"] >= 300 and counts["S100B"] >= 80 and counts["UCHL1"] >= 8


def test_mega_entropy_reproduces_thesis_s100b():
    import math
    rows = [r for r in read_csv(RESULTS / "mega_entropy_per_residue.csv")
            if r["protein"] == "S100B" and 22 <= int(r["position"]) <= 38]
    mean_bits = sum(float(r["entropy_bits"]) for r in rows) / len(rows)
    # thesis reported 0.0199 in natural-log units
    assert abs(mean_bits * math.log(2) - 0.0199) < 0.005


def test_evaluation_workbook_findings():
    import json
    summary = json.loads((RESULTS / "thesis_tables" / "summary.json").read_text())
    ev = list(summary["evaluation"].values())[0]
    assert ev["rmsd_columns"] == 3
    assert ev["proteins_in_sheet"] == ["GFAP"]


def test_interpro_drift_small():
    for r in read_csv(RESULTS / "interpro_drift.csv"):
        lost = [x for x in r["only_in_thesis_era"].split(";") if x]
        gained = [x for x in r["only_in_current"].split(";") if x]
        assert len(lost) <= 1 and len(gained) <= 1


def test_prosite_hits_have_valid_positions():
    seqs = {r.id.split("|")[0]: str(r.seq)
            for r in SeqIO.parse(DATA / "sequences.fasta", "fasta")}
    for row in read_csv(RESULTS / "prosite_hits.csv"):
        seq = seqs[row["protein"]]
        assert seq[int(row["start"]) - 1:int(row["end"])] == row["matched"]
