"""Compare thesis-era domain and secondary-structure evidence with fresh runs.

- InterProScan TSVs (iprscan5-*.tsv, 2022) and the GFAP HMMER TSV from the
  Drive tree are parsed and diffed against the current InterPro API
  results (results/domain_hits.csv): signatures gained/lost/coordinate
  shifts are database drift, reported as such.
- Predictor-era secondary structure: PSIPRED/JPred CSVs and I-TASSER
  .ss/.sa files (GFAP) are summarised into helix/strand/coil percentages
  and compared with this reanalysis's coordinate-derived assignment and
  the thesis PredictProtein values.
"""
import csv
from collections import Counter
from pathlib import Path

from common import DATA, RESULTS, ensure_dirs

DRIVE = DATA / "drive"


def parse_iprscan_tsv(path):
    hits = []
    for line in Path(path).read_text(errors="ignore").splitlines():
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        hits.append({"accession": parts[4], "database": parts[3],
                     "description": parts[5], "start": parts[6], "end": parts[7],
                     "evalue": parts[8]})
    return hits


def ss_from_string(s):
    s = "".join(c for c in s.upper() if c in "HEC")
    if not s:
        return None
    n = len(s)
    return {"helix_pct": round(100 * s.count("H") / n, 2),
            "strand_pct": round(100 * s.count("E") / n, 2),
            "coil_pct": round(100 * s.count("C") / n, 2), "n": n}


def parse_ss_file(path):
    """I-TASSER .ss files: lines of 'idx AA SS confidence' or bare strings."""
    chars = []
    for line in Path(path).read_text(errors="ignore").splitlines():
        parts = line.split()
        if len(parts) >= 3 and parts[2] in ("H", "E", "C"):
            chars.append(parts[2])
        elif set(line.strip()) <= set("HEC") and len(line.strip()) > 10:
            chars.extend(line.strip())
    return ss_from_string("".join(chars))


def main():
    ensure_dirs()
    manifest = list(csv.DictReader(open(DATA / "drive_manifest.csv")))
    # --- InterPro TSVs ---
    tsv_rows = []
    for m in manifest:
        if m["local_path"].endswith(".tsv"):
            for h in parse_iprscan_tsv(DATA / m["local_path"]):
                tsv_rows.append({"protein": m["protein"], "source_file": m["drive_path"], **h})
    if tsv_rows:
        with open(RESULTS / "thesis_interpro_tsv_hits.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(tsv_rows[0]))
            w.writeheader()
            w.writerows(tsv_rows)
    fresh = list(csv.DictReader(open(RESULTS / "domain_hits.csv")))
    drift = []
    for prot in ("GFAP", "S100B", "UCHL-1"):
        old = {r["accession"] for r in tsv_rows if r["protein"] == prot
               and r["accession"] not in ("-", "Query Accession", "Coil")}
        # member-database signatures only (exclude integrated IPR entries,
        # which InterProScan TSVs do not list as separate rows)
        new = {r["accession"] for r in fresh
               if r["protein"] == ("UCHL1" if prot == "UCHL-1" else prot)
               and not r["accession"].startswith("IPR")}
        drift.append({"protein": prot, "thesis_era_signatures": len(old),
                      "current_signatures": len(new),
                      "only_in_thesis_era": ";".join(sorted(old - new)),
                      "only_in_current": ";".join(sorted(new - old))})
        print(drift[-1])
    with open(RESULTS / "interpro_drift.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(drift[0]))
        w.writeheader()
        w.writerows(drift)

    # --- predictor-era SS ---
    ss_rows = []
    for m in manifest:
        if m["local_path"].endswith(".ss"):
            s = parse_ss_file(DATA / m["local_path"])
            if s:
                ss_rows.append({"protein": m["protein"], "source": "I-TASSER .ss",
                                "file": m["drive_path"], **s})
        elif m["local_path"].endswith(".csv") and ("psipred" in m["drive_path"].lower()
                                                   or "jpred" in m["drive_path"].lower()):
            text = (DATA / m["local_path"]).read_text(errors="ignore")
            letters = "".join(c for c in text if c in "HEC")
            s = ss_from_string(letters[-2000:]) if letters else None
            if s:
                ss_rows.append({"protein": m["protein"], "source": "PSIPRED/JPred CSV",
                                "file": m["drive_path"], **s})
    if ss_rows:
        with open(RESULTS / "thesis_era_ss.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(ss_rows[0]))
            w.writeheader()
            w.writerows(ss_rows)
        for prot in ("GFAP", "S100B", "UCHL-1"):
            sub = [r for r in ss_rows if r["protein"] == prot]
            if sub:
                print(prot, "thesis-era SS files:", len(sub),
                      "median helix:", sorted(r["helix_pct"] for r in sub)[len(sub) // 2])
    return drift, ss_rows


if __name__ == "__main__":
    main()
