"""Download the structured Drive subset of thesis artifacts.

Source: Google Drive folder "Biomarker for TBI" (id
1r1z6GNidpasqDFnBBjg7DIkrAbMXD8wA), inventoried in /tmp/master_inventory.json
(7,788 files). Selection:
  * all S100B (93) and UCHL-1 (14) PDB files
  * GFAP PDBs from "3. 3D - Structure" and "4. 3D - Refiner"
  * a sample of GFAP "5. Evaluation/2. TM Alignment" superposition outputs
    (all NON REFINED + first 3 per refiner subfolder)
  * the four root XLSX tables, the three MEGA alignments, pairwise-distance
    tables, InterPro TSVs, PSIPRED/JPred CSVs, GFAP .ss/.sa files and the
    S100B QMEAN model zips
Predictor/refiner labels are parsed from folder paths. A manifest
(data/drive_manifest.csv) records every downloaded file.
"""
import csv
import json
import re
import subprocess
from pathlib import Path

from common import DATA, ensure_dirs

INVENTORY = Path("/tmp/master_inventory.json")
DEST = DATA / "drive"

PREDICTORS = ["alphafold", "itasser", "i-tasser", "phyre2", "phyer2", "swiss",
              "robetta", "galaxyweb", "lomets", "orion", "quark", "cphmodels"]
REFINERS = ["3drefiner", "3d - refiner", "3d-refiner", "deeprefiner",
            "deep refiner", "galaxyrefiner", "galaxy refiner", "modrefiner",
            "mod refiner"]


def label(path, vocab):
    low = path.lower()
    for v in vocab:
        if v in low:
            return v
    return ""


def protein_of(path):
    for k in ("GFAP", "S100B", "UCHL-1"):
        if f"/{k}/" in path:
            return k
    return ""


def stage_of(path):
    for s in ("3. 3D - Structure", "4. 3D - Refiner", "5. Evaluation"):
        if s in path:
            return s
    return "other"


def select(files):
    chosen = []
    tm_by_refiner = {}
    for f in files:
        p = f["path"]
        low = p.lower()
        prot = protein_of(p)
        if low.endswith(".pdb"):
            if prot in ("S100B", "UCHL-1"):
                chosen.append(f)
            elif prot == "GFAP" and stage_of(p) in ("3. 3D - Structure", "4. 3D - Refiner"):
                chosen.append(f)
            elif prot == "GFAP" and "2. tm alignment" in low:
                sub = p.split("2. TM Alignment/")[1].split("/")[0]
                tm_by_refiner.setdefault(sub, []).append(f)
        elif any(k in p for k in ("Evaluation (version 1)", "Predication of Motifs.xlsx",
                                  "Conserved Region.xlsx", "Secondary Structutre")):
            chosen.append(f)
        elif low.endswith(".meg") or "pairwise distances.xls" in low:
            chosen.append(f)
        elif low.endswith(".tsv") and ("iprscan5" in low or "hmmer" in low):
            chosen.append(f)
        elif low.endswith((".ss", ".sa")) and prot == "GFAP":
            chosen.append(f)
        elif low.endswith(".csv") and ("psipred" in low or "jpred" in low):
            chosen.append(f)
        elif low.endswith(".zip") and "qmean" in low and prot == "S100B":
            chosen.append(f)
    for sub, group in tm_by_refiner.items():
        chosen.extend(group if sub == "NON REFINED" else group[:3])
    return chosen


def main():
    ensure_dirs()
    DEST.mkdir(parents=True, exist_ok=True)
    files = json.loads(INVENTORY.read_text())
    chosen = select(files)
    print(f"selected {len(chosen)} files")
    manifest = []
    for i, f in enumerate(chosen):
        rel = f["path"].replace("Biomarker for TBI/", "")
        dest = DEST / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        if not dest.exists() or dest.stat().st_size != f["size"]:
            r = subprocess.run(
                ["/opt/hatch/bin/hatch_gws_cli", "drive", "files", "get",
                 "--params", json.dumps({"fileId": f["id"], "alt": "media"}),
                 "--output", str(dest)],
                capture_output=True, text=True)
            if r.returncode != 0:
                print("FAILED", f["path"], r.stderr[:200])
                continue
        manifest.append({
            "drive_path": f["path"], "file_id": f["id"], "size": f["size"],
            "local_path": str(dest.relative_to(DEST.parent)),
            "protein": protein_of(f["path"]), "stage": stage_of(f["path"]),
            "predictor": label(f["path"], PREDICTORS),
            "refiner": label(f["path"], REFINERS),
        })
        if (i + 1) % 50 == 0:
            print(i + 1, "/", len(chosen))
    with open(DATA / "drive_manifest.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(manifest[0]))
        w.writeheader()
        w.writerows(manifest)
    print("downloaded", len(manifest), "files")
    return manifest


if __name__ == "__main__":
    main()
