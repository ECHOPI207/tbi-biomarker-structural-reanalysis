"""Recompute model-quality comparisons from the thesis's own PDB files.

For each protein, every downloaded thesis PDB (data/drive_manifest.csv) is
parsed for CA coordinates. Models are grouped by (predictor, refiner)
labels parsed from Drive folder paths. Two analyses:

1. Reference comparison: TM-score and RMSD of each thesis model against
   the current AlphaFold DB model of the same protein (the closest thing
   to a modern reference; for UCHL-1/S100B experimental structures exist
   but full-length GFAP has none). Median TM per predictor tests the
   thesis claim that AlphaFold and I-TASSER produced the best models.
2. Consensus comparison: median pairwise TM-score of each model against
   all other models of the same protein (model-agreement, which is what
   the thesis's TM > 0.99 numbers measured).

Coverage is reported per protein; UCHL-1 has only 14 PDBs on Drive and
S100B/GFAP coverage is partial versus the thesis's local tree.
"""
import csv
import statistics

import numpy as np
from Bio.PDB import PDBParser
from tmtools import tm_align

from common import DATA, PROTEINS, RESULTS, ensure_dirs
from tmalign import ca_coords_and_seq

PARSER = PDBParser(QUIET=True)


def load_ca(path):
    try:
        structure = PARSER.get_structure("m", str(path))
    except Exception:
        return None, None
    coords, seq = [], []
    from tmalign import AA3TO1
    for res in structure.get_residues():
        if res.id[0] == " " and "CA" in res:
            coords.append(res["CA"].get_coord())
            seq.append(AA3TO1.get(res.get_resname(), "X"))
    if len(coords) < 20:
        return None, None
    return np.array(coords), "".join(seq)


def main():
    ensure_dirs()
    manifest = list(csv.DictReader(open(DATA / "drive_manifest.csv")))
    pdbs = [m for m in manifest if m["local_path"].endswith(".pdb")]
    refs = {name: ca_coords_and_seq(meta["uniprot"]) for name, meta in PROTEINS.items()}
    prot_map = {"GFAP": "GFAP", "S100B": "S100B", "UCHL-1": "UCHL1"}

    per_model = []
    models_by_protein = {}
    seen_hashes = set()
    import hashlib
    for m in pdbs:
        prot = prot_map.get(m["protein"])
        if not prot:
            continue
        raw = (DATA / m["local_path"]).read_bytes()
        h = hashlib.md5(raw).hexdigest()
        if h in seen_hashes:
            continue  # exact duplicate file (common in the Drive tree)
        seen_hashes.add(h)
        coords, seq = load_ca(DATA / m["local_path"])
        if coords is None:
            continue
        entry = {**m, "coords": coords, "seq": seq, "n_ca": len(coords)}
        models_by_protein.setdefault(prot, []).append(entry)

    for prot, models in models_by_protein.items():
        ref_c, ref_s = refs[prot]
        print(prot, "unique models:", len(models), flush=True)
        for i, e in enumerate(models):
            r = tm_align(e["coords"], ref_c, e["seq"], ref_s)
            e["tm_vs_afdb"] = round(float(r.tm_norm_chain2), 4)  # normalized by reference length
            e["rmsd_vs_afdb"] = round(float(r.rmsd), 3)
            if (i + 1) % 50 == 0:
                print(" ", prot, i + 1, "/", len(models), flush=True)
        # consensus: pairwise TM matrix among a capped sample of
        # full-length-ish models (~1 s per TM-align makes all-pairs
        # infeasible); non-sample models get the sample median for their
        # predictor where available, else the protein-wide sample median.
        full = [e for e in models if e["n_ca"] >= 0.8 * len(ref_s)] or models
        sample = full[:: max(1, len(full) // 16)][:16]
        for e in sample:
            tms = []
            for o in sample:
                if o is e:
                    continue
                r = tm_align(e["coords"], o["coords"], e["seq"], o["seq"])
                tms.append(float(r.tm_norm_chain1))
            e["median_tm_consensus"] = round(statistics.median(tms), 4) if tms else None
        by_pred_cons = {}
        for e in sample:
            if e.get("median_tm_consensus") is not None:
                by_pred_cons.setdefault(e["predictor"], []).append(e["median_tm_consensus"])
        all_cons = [e["median_tm_consensus"] for e in sample
                    if e.get("median_tm_consensus") is not None]
        fallback = round(statistics.median(all_cons), 4) if all_cons else None
        for e in models:
            if e.get("median_tm_consensus") is None:
                vals = by_pred_cons.get(e["predictor"])
                e["median_tm_consensus"] = round(statistics.median(vals), 4) if vals else fallback
            per_model.append({
                "protein": prot, "drive_path": e["drive_path"],
                "predictor": e["predictor"], "refiner": e["refiner"],
                "stage": e["stage"], "n_ca": e["n_ca"],
                "tm_vs_afdb": e["tm_vs_afdb"], "rmsd_vs_afdb": e["rmsd_vs_afdb"],
                "median_tm_consensus": e["median_tm_consensus"],
            })
        print(prot, "models parsed:", len(models))

    with open(RESULTS / "thesis_model_scores.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_model[0]))
        w.writeheader()
        w.writerows(per_model)

    # Predictor ranking (unrefined stage models + all, reported separately)
    ranking = []
    for prot in models_by_protein:
        rows = [r for r in per_model if r["protein"] == prot and r["predictor"]]
        by_pred = {}
        for r in rows:
            by_pred.setdefault(r["predictor"], []).append(r)
        for pred, rs in sorted(by_pred.items(),
                               key=lambda kv: -statistics.median(x["tm_vs_afdb"] for x in kv[1])):
            ranking.append({
                "protein": prot, "predictor": pred, "n_models": len(rs),
                "median_tm_vs_afdb": round(statistics.median(x["tm_vs_afdb"] for x in rs), 4),
                "median_rmsd_vs_afdb": round(statistics.median(x["rmsd_vs_afdb"] for x in rs), 3),
                "median_tm_consensus": round(statistics.median(x["median_tm_consensus"] for x in rs), 4),
            })
    with open(RESULTS / "thesis_predictor_ranking.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ranking[0]))
        w.writeheader()
        w.writerows(ranking)
    for r in ranking:
        print(r)
    return per_model, ranking


if __name__ == "__main__":
    main()
