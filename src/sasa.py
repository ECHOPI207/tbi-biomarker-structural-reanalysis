"""Per-residue solvent accessibility and buried-residue fractions.

SASA is computed with the Shrake-Rupley algorithm (Biopython, probe 1.4 A,
100 points per atom). Relative SASA uses the theoretical maximum ASA values
of Tien et al. (PLoS ONE 2013, empirical maxima). A residue is "buried"
when rSASA < 0.25 (primary threshold); fractions at 0.20 and 0.30 are also
reported as a sensitivity analysis, because the thesis (PredictProtein
solvent-accessibility classes) used a different burial definition.
"""
import csv

from Bio.PDB import PDBParser, ShrakeRupley

from common import DATA, PROTEINS, RESULTS, ensure_dirs

# Tien et al. 2013 empirical maximum ASA (A^2)
MAX_ASA = {
    "ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167, "GLN": 225,
    "GLU": 223, "GLY": 104, "HIS": 224, "ILE": 197, "LEU": 201, "LYS": 236,
    "MET": 224, "PHE": 240, "PRO": 159, "SER": 155, "THR": 172, "TRP": 285,
    "TYR": 263, "VAL": 174,
}


def analyse(name, uniprot):
    structure = PDBParser(QUIET=True).get_structure("m", str(DATA / f"{uniprot}.pdb"))
    sr = ShrakeRupley(probe_radius=1.4, n_points=100)
    sr.compute(structure, level="R")
    rows = []
    for res in structure.get_residues():
        if res.id[0] != " ":
            continue
        resname = res.get_resname()
        rsasa = res.sasa / MAX_ASA[resname]
        rows.append({"protein": name, "position": res.id[1], "resname": resname,
                     "sasa": round(res.sasa, 2), "rsasa": round(rsasa, 4)})
    summary = {"protein": name, "n_residues": len(rows),
               "total_sasa": round(sum(r["sasa"] for r in rows), 1)}
    for thr in (0.20, 0.25, 0.30):
        buried = sum(1 for r in rows if r["rsasa"] < thr)
        summary[f"buried_pct_{thr:.2f}"] = round(100 * buried / len(rows), 2)
    return summary, rows


def main():
    ensure_dirs()
    summaries, all_rows = [], []
    for name, meta in PROTEINS.items():
        s, rows = analyse(name, meta["uniprot"])
        summaries.append(s)
        all_rows.extend(rows)
        print(s)
    with open(RESULTS / "sasa_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summaries[0]))
        w.writeheader()
        w.writerows(summaries)
    with open(RESULTS / "sasa_per_residue.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0]))
        w.writeheader()
        w.writerows(all_rows)
    return summaries


if __name__ == "__main__":
    main()
