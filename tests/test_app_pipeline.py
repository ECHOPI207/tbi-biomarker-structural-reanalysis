"""Tests for the Streamlit app's pipeline functions (app/pipeline.py).

Offline tests exercise sequence handling, PTM patterns and the full
structure analysis on the repo's bundled AlphaFold models. Network tests
are marked and skipped when the services are unreachable.
"""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "app"))
import pipeline as pl  # noqa: E402

S100B_SEQ = pl.EXAMPLES["S100B (P04271)"]["sequence"]


def test_clean_sequence_fasta_and_raw():
    seq, problems = pl.clean_sequence(">x test\nMSELEKAMVA\nLIDVFHQY\n")
    assert seq == "MSELEKAMVALIDVFHQY"
    assert problems == []
    seq2, problems2 = pl.clean_sequence("mselek 123 amva")
    assert seq2 == "MSELEKAMVA"
    assert problems2 == []


def test_clean_sequence_flags_bad_input():
    seq, problems = pl.clean_sequence("")
    assert seq == "" and problems
    seq, problems = pl.clean_sequence("ACDE*FGH")
    assert seq == "ACDEFGH"


def test_sequence_stats_s100b():
    s = pl.sequence_stats(S100B_SEQ)
    assert s["length"] == 92
    assert s["starts_with_M"] is True
    assert abs(sum(s["composition_pct"].values()) - 100.0) < 1.0
    assert s["cysteines"] == S100B_SEQ.count("C")


def test_ptm_pattern_scan_finds_sequons_and_kinase_sites():
    hits, source = pl.ptm_pattern_scan(S100B_SEQ, prosite_text=None)
    assert source == "builtin-fallback"
    ids = {h["pattern_id"] for h in hits}
    assert ids & {"CK2_PHOSPHO_SITE", "PKC_PHOSPHO_SITE", "CAMP_PHOSPHO_SITE"}
    for h in hits:
        assert 1 <= h["start"] <= h["end"] <= len(S100B_SEQ)
        assert S100B_SEQ[h["start"] - 1:h["end"]] == h["matched"]
    # Sequon logic on a synthetic carrier (S100B itself has no N-X-S/T).
    hits2, _ = pl.ptm_pattern_scan("MAAANASAACDEFGHIK", prosite_text=None)
    seq_hits = [h for h in hits2 if h["pattern_id"] == "N-GLYC-SEQUON"]
    assert len(seq_hits) == 1 and seq_hits[0]["start"] == 5


def test_prosite_to_regex_conversion():
    rx = pl.prosite_to_regex("[RK]-[RK]-x-[ST]")
    import re
    assert re.fullmatch(rx, "RRAST"[0:4]) or re.search(rx, "RKAT")
    rx2 = pl.prosite_to_regex("N-{P}-[ST]-{P}")
    assert re.fullmatch(rx2, "NASA")
    assert not re.fullmatch(rx2, "NPSP")


def test_structure_analysis_on_bundled_s100b_model():
    pdb = (ROOT / "data" / "P04271.pdb").read_text()
    out = pl.analyse_structure(pdb)
    s = out["summary"]
    assert s["n_residues"] == 92
    # S100B is an all-alpha EF-hand protein: helix dominant, strand minimal.
    assert s["helix_pct"] > 50
    assert s["strand_pct"] < 10
    assert abs(s["helix_pct"] + s["strand_pct"] + s["coil_pct"] - 100.0) < 0.5
    assert 0 < s["buried_pct"] < 100
    assert s["mean_plddt"] > 80
    assert s["rama_favoured_pct"] > 85
    assert len(out["per_residue"]) == 92
    row = out["per_residue"][0]
    assert row["residue"] == "M" and row["ss"] in "HGIEC"


def test_structure_analysis_matches_repo_recomputation():
    """App numbers must agree with the published reanalysis values."""
    pdb = (ROOT / "data" / "P09936.pdb").read_text()
    s = pl.analyse_structure(pdb)["summary"]
    assert abs(s["helix_pct"] - 39.5) < 1.5
    assert abs(s["buried_pct"] - 56.95) < 1.5


def test_charts_and_pdf_render():
    pdb = (ROOT / "data" / "P04271.pdb").read_text()
    out = pl.analyse_structure(pdb)
    for fig in (pl.chart_ramachandran(out["per_residue"]),
                pl.chart_rsasa(out["per_residue"]),
                pl.chart_ss_track(out["per_residue"]),
                pl.chart_composition(pl.sequence_stats(S100B_SEQ)["composition_pct"])):
        png = pl.fig_to_png_bytes(fig)
        assert png[:8] == b"\x89PNG\r\n\x1a\n" and len(png) > 2000
    pdf = pl.build_pdf_summary("S100B test", [("Length", 92)], ["note"])
    assert pdf[:4] == b"%PDF"


def test_esmfold_rejects_long_sequence():
    with pytest.raises(pl.PipelineError):
        pl.fold_esmfold("A" * 401)


@pytest.mark.network
def test_uniprot_and_interpro_live():
    try:
        u = pl.fetch_uniprot("P04271")
    except Exception as e:  # network unavailable in CI sandbox
        pytest.skip(f"UniProt unreachable: {e}")
    assert u["sequence"] == S100B_SEQ
    assert u["gene"] == "S100B"
    domains = pl.fetch_interpro_domains("P04271")
    assert any(d["accession"] and "05027" in str(d["accession"]) or
               "EF-hand" in str(d["name"]) for d in domains)
    cls = pl.fetch_classification("P04271")
    assert any("1.10.238" in str(c["accession"]) for c in cls)
