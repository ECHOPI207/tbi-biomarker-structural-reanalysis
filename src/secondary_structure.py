"""Secondary-structure assignment from PDB coordinates (DSSP-lite).

Method: backbone hydrogen bonds are detected with the Kabsch-Sander
electrostatic energy used by DSSP (Kabsch & Sander, Biopolymers 1983):

    E = 27.888 * (1/rON + 1/rCH - 1/rOH - 1/rCN)  kcal/mol

An H-bond is called when E < -0.5 kcal/mol. Amide H positions (absent in
AlphaFold models) are reconstructed geometrically: H lies on the extension
of the C(prev)->N bond direction bisected against N->CA, at 1.0 A from N,
following the standard DSSP approximation.

Assignment (simplified DSSP):
  * alpha helix: two consecutive i -> i+4 H-bonds (turns), residues covered
  * 3-10 helix:  two consecutive i -> i+3 H-bonds
  * pi helix:    two consecutive i -> i+5 H-bonds
  * strand:      residue participates in a bridge (parallel or antiparallel
                 H-bond pattern between two segments, DSSP bridge rules
                 simplified to the two canonical ladder patterns)
  * coil:        everything else

This is a documented simplification of full DSSP (no bend/turn/bridge-bend
classes; helices take precedence over strand on overlap). The thesis values
came from sequence-based predictors (PredictProtein/PSIPRED consensus), so
exact agreement is not expected; agreement within a few percentage points
is the meaningful check.
"""
import csv
import math

import numpy as np
from Bio.PDB import PDBParser

from common import DATA, PROTEINS, RESULTS, ensure_dirs

F1F2 = 27.888  # kcal/mol * A, DSSP constant (332 * 0.42 * 0.20)


def load_backbone(pdb_path):
    structure = PDBParser(QUIET=True).get_structure("m", str(pdb_path))
    chain = next(structure.get_chains())
    residues = []
    for res in chain:
        if res.id[0] != " ":
            continue
        atoms = {a.get_name(): a.get_coord() for a in res if a.get_name() in ("N", "CA", "C", "O")}
        if len(atoms) == 4:
            residues.append((res.id[1], res.get_resname(), atoms))
    return residues


def place_hydrogens(residues):
    """Reconstruct amide H coordinates; returns list parallel to residues."""
    hs = []
    for i, (_, _, at) in enumerate(residues):
        if i == 0:
            hs.append(None)
            continue
        prev_c = residues[i - 1][2]["C"]
        n, ca = at["N"], at["CA"]
        v1 = (n - prev_c) / np.linalg.norm(n - prev_c)
        v2 = (ca - n) / np.linalg.norm(ca - n)
        direction = v1 - v2
        direction = direction / np.linalg.norm(direction)
        hs.append(n + direction * 1.0)
    return hs


def hbond_energy(c_o, n_h):
    """Kabsch-Sander energy for donor (N,H) to acceptor (C,O)."""
    (c, o), (n, h) = c_o, n_h
    r_on = np.linalg.norm(o - n)
    r_ch = np.linalg.norm(c - h)
    r_oh = np.linalg.norm(o - h)
    r_cn = np.linalg.norm(c - n)
    return F1F2 * (1 / r_on + 1 / r_ch - 1 / r_oh - 1 / r_cn)


def find_hbonds(residues, hs):
    """Return set of (donor_index, acceptor_index) H-bonds, 0-based."""
    bonds = set()
    n = len(residues)
    for i in range(n):          # acceptor residue i (C=O)
        c_o = (residues[i][2]["C"], residues[i][2]["O"])
        for j in range(n):      # donor residue j (N-H)
            if hs[j] is None or abs(i - j) < 2:
                continue
            if np.linalg.norm(c_o[1] - residues[j][2]["N"]) > 4.5:
                continue
            if hbond_energy(c_o, (residues[j][2]["N"], hs[j])) < -0.5:
                bonds.add((j, i))
    return bonds


def assign(residues, bonds):
    n = len(residues)
    ss = ["C"] * n

    def has(donor, acceptor):
        return (donor, acceptor) in bonds

    # Helices: consecutive turns of the same type
    for step, label in ((4, "H"), (3, "G"), (5, "I")):
        for i in range(n - step - 1):
            if has(i + step, i) and has(i + step + 1, i + 1):
                for k in range(i + 1, i + step + 1):
                    if ss[k] == "C":
                        ss[k] = label
    # Bridges -> strand (simplified DSSP ladder patterns)
    strand = set()
    for i in range(n):
        for j in range(n):
            if abs(i - j) < 3:
                continue
            antiparallel = has(i, j) and has(j, i)
            parallel = (i > 0 and j + 1 < n and has(i - 1, j) and has(j + 1, i))
            if antiparallel or parallel:
                strand.add(i)
                strand.add(j)
    for k in strand:
        if ss[k] == "C":
            ss[k] = "E"
    return ss


def analyse(name, uniprot):
    residues = load_backbone(DATA / f"{uniprot}.pdb")
    hs = place_hydrogens(residues)
    bonds = find_hbonds(residues, hs)
    ss = assign(residues, bonds)
    n = len(ss)
    helix = sum(1 for s in ss if s in "HGI")
    strand = sum(1 for s in ss if s == "E")
    coil = n - helix - strand
    rows = [{"protein": name, "position": residues[i][0], "resname": residues[i][1],
             "ss": ss[i]} for i in range(n)]
    summary = {"protein": name, "n_residues": n,
               "helix_pct": round(100 * helix / n, 2),
               "strand_pct": round(100 * strand / n, 2),
               "coil_pct": round(100 * coil / n, 2),
               "n_hbonds": len(bonds)}
    return summary, rows


def main():
    ensure_dirs()
    summaries, all_rows = [], []
    for name, meta in PROTEINS.items():
        s, rows = analyse(name, meta["uniprot"])
        summaries.append(s)
        all_rows.extend(rows)
        print(s)
    with open(RESULTS / "secondary_structure_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summaries[0]))
        w.writeheader()
        w.writerows(summaries)
    with open(RESULTS / "secondary_structure_per_residue.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0]))
        w.writeheader()
        w.writerows(all_rows)
    return summaries


if __name__ == "__main__":
    main()
