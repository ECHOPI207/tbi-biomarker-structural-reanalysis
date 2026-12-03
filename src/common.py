"""Shared constants and helpers for the TBI biomarker structural reanalysis."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
FIGURES = RESULTS / "figures"

PROTEINS = {
    "GFAP": {"refseq": "NP_002046.1", "uniprot": "P14136", "expected_len": 432},
    "S100B": {"refseq": "NP_006263.1", "uniprot": "P04271", "expected_len": 92},
    "UCHL1": {"refseq": "NP_004172.2", "uniprot": "P09936", "expected_len": 223},
}

# Thesis-reported values (BioTechnologia 2025, DOI 10.5114/bta/202470), Results sections.
THESIS = {
    "GFAP": {"helix": 65.0, "strand": 6.2, "coil": 28.7, "buried": 63.89,
             "domains": ["pfam00038", "pfam04732"], "motifs": 4, "ptms": 2},
    "S100B": {"helix": 67.39, "strand": 0.0, "coil": 32.61, "buried": 66.30,
              "domains": ["cd05027"], "motifs": 8, "ptms": 3},
    "UCHL1": {"helix": 40.81, "strand": 17.94, "coil": 41.26, "buried": 57.40,
              "domains": ["cd09616"], "motifs": 1, "ptms": 1},
}
THESIS_STRING_GFAP_S100B = 0.925
THESIS_CONSERVED = {
    "S100B": [(22, 38, 0.0199)],
    "GFAP": [(367, 398, 0.0000)],
}
CATALYTIC_TRIAD_UCHL1 = {"Cys": 90, "His": 161, "Asp": 176}


def ensure_dirs():
    for d in (DATA, RESULTS, FIGURES):
        d.mkdir(parents=True, exist_ok=True)
