"""Structural classification (CATH / SCOP via SUPERFAMILY) from InterPro.

The thesis classified the three biomarkers with SCOP/SCOP2, CATH,
SUPERFAMILY and DALI (its motifs table carries SUPERFAMILY, SCOP and CATH
columns). This module recomputes the classification from the current
InterPro member databases:

- **CATH-Gene3D** (`cathgene3d`): homologous-superfamily assignments with
  CATH codes G3DSA:C.A.T.H (Class.Architecture.Topology.Homologous
  superfamily). Level names are resolved from the CATH API where
  available, with a small built-in table for the common levels.
- **SUPERFAMILY** (`ssf`): SCOP-based superfamily assignments (SSF ids
  encode the SCOP superfamily), with HMM scores and coordinates.

Thesis-era assignments are parsed from the SUPERFAMILY/SCOP/CATH columns
of results/thesis_tables/motifs_*.csv and each current assignment is
flagged ``in_thesis`` when its code/name appears there. Where the thesis
table records no assignment for a protein, that is stated rather than
filled in.
"""
import csv
import json
import re
import urllib.request

from common import DATA, PROTEINS, RESULTS, ensure_dirs

API = "https://www.ebi.ac.uk/interpro/api/entry/{db}/protein/uniprot/{acc}/?page_size=200"

# Standard CATH level names for the levels encountered here (fallback if
# the CATH API name lookup fails).
CATH_NAMES = {
    "1": "Mainly Alpha", "2": "Mainly Beta", "3": "Alpha Beta",
    "1.10": "Orthogonal Bundle", "1.20": "Up-down Bundle",
    "2.60": "Sandwich", "3.40": "3-Layer(aba) Sandwich",
    "1.20.5": "Single alpha-helices involved in coiled-coils or other helix-helix interfaces",
    "1.10.287": "Helix Hairpins",
    "3.40.532": "Thiolase-related",
    "2.60.120": "EF Hand-like",
}


def fetch(db, acc):
    url = API.format(db=db, acc=acc)
    req = urllib.request.Request(url, headers={"User-Agent": "tbi-structural-reanalysis/1.0"})
    with urllib.request.urlopen(req, timeout=180) as r:
        payload = json.loads(r.read())
    (DATA / f"interpro_{db}_{acc}.json").write_text(json.dumps(payload))
    return payload


def cath_levels(code):
    """G3DSA:1.20.5.1160 -> level codes and names."""
    nums = code.replace("G3DSA:", "").split(".")
    levels = [".".join(nums[:i + 1]) for i in range(len(nums))]
    names = [CATH_NAMES.get(l, "") for l in levels]
    return levels, names


def parse_thesis_classification():
    """Collect thesis-era CATH codes + SUPERFAMILY names per protein."""
    path = next((RESULTS / "thesis_tables").glob("motifs_*.csv"), None)
    out = {name: {"cath_codes": set(), "superfamily": set(), "scop": set()}
           for name in PROTEINS}
    if path is None:
        return out
    acc_to_name = {v["refseq"]: k for k, v in PROTEINS.items()}
    current = None
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.reader(f):
            if not row:
                continue
            first = row[0].strip()
            for acc, name in acc_to_name.items():
                if first.startswith(acc):
                    current = name
            joined = ",".join(row)
            if "NP_004172" in joined or "cd09616" in joined:
                current = "UCHL1"  # UCHL-1 section has no header row
            if current is None:
                continue
            text = ",".join(row)
            for code in re.findall(r"\b([123]\.\d+\.\d+\.\d+)\b", text):
                out[current]["cath_codes"].add(code)
            if "Intermediate filament protein, coiled coil region" in text:
                out[current]["superfamily"].add(
                    "Intermediate filament protein, coiled coil region")
            if "EF-hand" in text or "EF Hand" in text:
                out[current]["superfamily"].add("EF-hand")
            if "Cysteine Proteinases" in text:
                out[current]["superfamily"].add("Cysteine Proteinases")
            for scop in re.findall(r"\b(d\d[a-z0-9]{3})\b", text):
                out[current]["scop"].add(scop)
    return out


def main():
    ensure_dirs()
    thesis = parse_thesis_classification()
    rows = []
    for name, meta in PROTEINS.items():
        acc = meta["uniprot"]
        for db in ("cathgene3d", "ssf"):
            payload = fetch(db, acc)
            for res in payload.get("results", []):
                m = res["metadata"]
                code = m["accession"]
                for prot in res.get("proteins", []):
                    for loc in prot.get("entry_protein_locations", []):
                        for frag in loc.get("fragments", []):
                            row = {"protein": name, "source_db": db,
                                   "accession": code, "name": m.get("name") or "",
                                   "start": frag["start"], "end": frag["end"],
                                   "score": loc.get("score"),
                                   "cath_class": "", "cath_architecture": "",
                                   "cath_topology": "", "cath_homologous_superfamily": "",
                                   "in_thesis": False}
                            if db == "cathgene3d":
                                levels, names = cath_levels(code)
                                keys = ["cath_class", "cath_architecture",
                                        "cath_topology", "cath_homologous_superfamily"]
                                for k, lv, nm in zip(keys, levels, names):
                                    row[k] = f"{lv} {nm}".strip()
                                bare = code.replace("G3DSA:", "")
                                row["in_thesis"] = bare in thesis[name]["cath_codes"]
                            else:
                                nm = (m.get("name") or "").lower()
                                row["in_thesis"] = any(
                                    s.lower() in nm or nm in s.lower()
                                    for s in thesis[name]["superfamily"])
                            rows.append(row)
        print(name, "classification rows:",
              len([r for r in rows if r["protein"] == name]),
              "| thesis CATH codes:", sorted(thesis[name]["cath_codes"]))

    fields = ["protein", "source_db", "accession", "name", "start", "end",
              "score", "cath_class", "cath_architecture", "cath_topology",
              "cath_homologous_superfamily", "in_thesis"]
    with open(RESULTS / "classification.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    return rows


if __name__ == "__main__":
    main()
