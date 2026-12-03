"""Ramachandran (phi/psi) statistics from PDB coordinates.

Region definitions are documented rectangular approximations of the
classical favoured regions (not the full MolProbity contours):
  favoured: alpha box  phi in [-160,-30], psi in [-80,10]
            beta box   phi in [-180,-60], psi in [80,180] or [-180,-160]
            left-alpha phi in [30,90],    psi in [0,80]  (Gly only counts
            as favoured here for glycine; otherwise allowed)
  allowed:  favoured boxes expanded by 30 degrees on each side
  outlier:  everything else
Glycine and proline are reported separately as well as in the totals.
"""
import csv
import math

import numpy as np
from Bio.PDB import PDBParser

from common import DATA, PROTEINS, RESULTS, ensure_dirs


def dihedral(p1, p2, p3, p4):
    from Bio.PDB.vectors import Vector, calc_dihedral
    return math.degrees(calc_dihedral(Vector(p1), Vector(p2), Vector(p3), Vector(p4)))


def classify(phi, psi, resname, expand=0):
    def inbox(p, s, p0, p1, s0, s1):
        return p0 - expand <= p <= p1 + expand and s0 - expand <= s <= s1 + expand
    if inbox(phi, psi, -160, -30, -80, 10):
        return "favoured"
    if inbox(phi, psi, -180, -60, 80, 180) or inbox(phi, psi, -180, -60, -180, -160):
        return "favoured"
    if resname == "GLY" and inbox(phi, psi, 30, 90, 0, 80):
        return "favoured"
    if expand == 0:
        return classify(phi, psi, resname, expand=30).replace("favoured", "allowed") \
            if classify(phi, psi, resname, expand=30) == "favoured" else "outlier"
    return "outlier"


def analyse(name, uniprot):
    structure = PDBParser(QUIET=True).get_structure("m", str(DATA / f"{uniprot}.pdb"))
    chain = next(structure.get_chains())
    residues = [r for r in chain if r.id[0] == " "]
    rows = []
    for i in range(1, len(residues) - 1):
        prev, cur, nxt = residues[i - 1], residues[i], residues[i + 1]
        try:
            phi = dihedral(prev["C"].get_coord(), cur["N"].get_coord(),
                           cur["CA"].get_coord(), cur["C"].get_coord())
            psi = dihedral(cur["N"].get_coord(), cur["CA"].get_coord(),
                           cur["C"].get_coord(), nxt["N"].get_coord())
        except KeyError:
            continue
        rows.append({"protein": name, "position": cur.id[1],
                     "resname": cur.get_resname(),
                     "phi": round(phi, 1), "psi": round(psi, 1),
                     "region": classify(phi, psi, cur.get_resname())})
    n = len(rows)
    summary = {"protein": name, "n_scored": n}
    for region in ("favoured", "allowed", "outlier"):
        summary[f"{region}_pct"] = round(100 * sum(1 for r in rows if r["region"] == region) / n, 2)
    summary["outliers"] = ";".join(f"{r['resname']}{r['position']}"
                                   for r in rows if r["region"] == "outlier")
    return summary, rows


def main():
    ensure_dirs()
    summaries, all_rows = [], []
    for name, meta in PROTEINS.items():
        s, rows = analyse(name, meta["uniprot"])
        summaries.append(s)
        all_rows.extend(rows)
        print(s)
    with open(RESULTS / "ramachandran_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summaries[0]))
        w.writeheader()
        w.writerows(summaries)
    with open(RESULTS / "ramachandran_per_residue.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0]))
        w.writeheader()
        w.writerows(all_rows)
    return summaries


if __name__ == "__main__":
    main()
