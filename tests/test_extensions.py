"""Tests for the PTM / classification / ESMFold extension modules."""
import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from common import FIGURES, RESULTS
import ptm


def read_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def test_ptm_sites_schema_and_sources():
    rows = read_csv(RESULTS / "ptm_sites.csv")
    assert rows
    assert {r["source"] for r in rows} == {
        "uniprot_curated", "pattern_prediction", "thesis_motifscan"}
    for r in rows:
        assert int(r["start"]) >= 1 and int(r["end"]) >= int(r["start"])


def test_ptm_curated_experimental_evidence_present():
    rows = read_csv(RESULTS / "ptm_sites.csv")
    gfap_exp = [r for r in rows if r["protein"] == "GFAP"
                and r["source"] == "uniprot_curated"
                and "ECO:0000269" in r["evidence_codes"]]
    # GFAP Thr7/Ser13 phosphorylation by AURKB/ROCK1 is experimentally
    # evidenced in UniProt (PubMed 12686604, 9099667).
    assert any(r["start"] == "7" for r in gfap_exp)
    assert len(gfap_exp) >= 2


def test_sequon_scan_correctness():
    hits = ptm.sequon_hits({"X": "AANLTANPSNNS"})
    starts = [h["start"] for h in hits]
    assert starts == [3, 10]  # NLT at 3, NNS at 10; NPS excluded (X=P)


def test_ptm_summary_verdicts_consistent():
    for r in read_csv(RESULTS / "ptm_summary.csv"):
        total = (int(r["thesis_supported"]) + int(r["thesis_pattern_only"])
                 + int(r["thesis_not_reproduced"]))
        assert total == int(r["thesis_motifscan_rows"])
        assert int(r["uniprot_experimental_sites"]) <= int(r["uniprot_curated_sites"])


def test_classification_cath_codes_and_uchl1():
    rows = read_csv(RESULTS / "classification.csv")
    cath = [r for r in rows if r["source_db"] == "cathgene3d"]
    assert cath
    for r in cath:
        assert re.fullmatch(r"G3DSA:[123]\.\d+\.\d+\.\d+", r["accession"])
        assert r["cath_class"] and r["cath_topology"]
    uchl1 = {r["accession"] for r in cath if r["protein"] == "UCHL1"}
    assert "G3DSA:3.40.532.10" in uchl1
    ssf = {r["accession"] for r in rows if r["source_db"] == "ssf"}
    assert {"SSF64593", "SSF47473", "SSF54001"} <= ssf


def test_esmfold_tm_bounds_and_fold_sanity():
    rows = read_csv(RESULTS / "esmfold_comparison.csv")
    assert {r["protein"] for r in rows} == {"GFAP", "S100B", "UCHL1"}
    for r in rows:
        tm = float(r["tm_score_norm_alphafold"])
        assert 0.0 <= tm <= 1.0
        assert 0.0 <= float(r["ss_agreement_pct"]) <= 100.0
    s100b = next(r for r in rows if r["protein"] == "S100B")
    assert float(s100b["tm_score_norm_alphafold"]) > 0.5  # same fold


def test_workflow_figure_exists():
    fig = FIGURES / "workflow.png"
    assert fig.exists() and fig.stat().st_size > 10_000
    assert (FIGURES / "esmfold_tm.png").exists()


def test_comparison_table_has_extension_rows():
    rows = read_csv(RESULTS / "comparison_table.csv")
    metrics = [r["metric"] for r in rows]
    assert any("PTM site count" in m for m in metrics)
    assert any("structural classification" in m for m in metrics)
    assert any("ESMFold vs AlphaFold" in m for m in metrics)
    ptm_rows = [r for r in rows if "PTM site count" in r["metric"]]
    assert all("not recomputed" not in r["recomputed_value"] for r in ptm_rows)
