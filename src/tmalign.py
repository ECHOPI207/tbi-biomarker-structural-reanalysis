"""Pairwise TM-scores between the three AlphaFold models (tmtools).

TM-score is a fold-similarity measure between two structures; a value
above ~0.5 indicates the same fold, and 1.0 is identity. The thesis
reported TM-scores > 0.99 for its best models: that number came from
TM-align comparisons among the top-ranked predicted models of the SAME
protein (model-vs-model agreement), not from comparison against an
experimental reference structure, which does not exist for full-length
GFAP. Here we report the honest quantities available: self TM-scores
(1.0 by construction, a pipeline sanity check) and the cross-protein
TM-score matrix, which quantifies how different the three folds are.
"""
import csv

import numpy as np
from Bio.PDB import PDBParser
from Bio import SeqIO
from tmtools import tm_align

from common import DATA, PROTEINS, RESULTS, ensure_dirs

AA3TO1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
          "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
          "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
          "TYR": "Y", "VAL": "V"}


def ca_coords_and_seq(uniprot):
    structure = PDBParser(QUIET=True).get_structure("m", str(DATA / f"{uniprot}.pdb"))
    coords, seq = [], []
    for res in structure.get_residues():
        if res.id[0] == " " and "CA" in res:
            coords.append(res["CA"].get_coord())
            seq.append(AA3TO1[res.get_resname()])
    return np.array(coords), "".join(seq)


def main():
    ensure_dirs()
    data = {name: ca_coords_and_seq(meta["uniprot"]) for name, meta in PROTEINS.items()}
    rows = []
    names = list(PROTEINS)
    for a in names:
        for b in names:
            ca, sa = data[a]
            cb, sb = data[b]
            res = tm_align(ca, cb, sa, sb)
            rows.append({"protein_a": a, "protein_b": b,
                         "tm_score_norm_a": round(float(res.tm_norm_chain1), 4),
                         "tm_score_norm_b": round(float(res.tm_norm_chain2), 4),
                         "rmsd": round(float(res.rmsd), 3)})
            print(rows[-1])
    with open(RESULTS / "tm_score_matrix.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return rows


if __name__ == "__main__":
    main()
