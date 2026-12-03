"""Post-translational modification (PTM) sites: curated evidence + patterns.

The thesis reported curated PTM counts (GFAP 2, S100B 3, UCHL-1 1) from
NetPhos-class prediction servers and MotifScan pattern hits, none of which
was recomputed in the first pass of this reanalysis. This module replaces
that gap with two explicitly different evidence classes:

1. **Curated sites** — UniProtKB feature-table entries (MOD_RES, LIPID,
   CARBOHYD, DISULFID, CROSSLNK) for P14136 / P04271 / P09936, each with
   its ECO evidence codes. ECO:0000269 = experimental evidence used in
   manual assertion; ECO:0000250 = sequence-similarity evidence. These
   are literature-backed annotations, not predictions made here.
2. **Pattern predictions** — PROSITE patterns whose descriptions are
   PTM-related (phosphorylation, glycosylation, myristoylation,
   amidation, sulfation, prenylation, ...), scanned against the three
   sequences, plus an explicit N-glycosylation sequon scan (N-X-S/T,
   X != P). Pattern hits are *predictions of possible sites*, with high
   false-positive rates; they are never presented as measurements.

The thesis's own MotifScan pattern rows are parsed from
results/thesis_tables/motifs_*.csv and each is classified as:
``supported`` (a curated UniProt site of the same modification class
within +/-3 residues), ``pattern-only`` (our scan reproduces the pattern
class at that position but no curated evidence exists), or
``not-reproduced`` (the pattern does not match the current sequence at
the stated position).
"""
import csv
import json
import re
import urllib.request
from pathlib import Path

from Bio import SeqIO

from common import DATA, PROTEINS, RESULTS, THESIS, ensure_dirs
import motifs as motifs_mod

UNIPROT_URL = ("https://rest.uniprot.org/uniprotkb/{acc}.json"
               "?fields=accession,ft_mod_res,ft_lipid,ft_carbohyd,"
               "ft_disulfid,ft_crosslnk")

PTM_FEATURE_TYPES = {"Modified residue", "Lipidation", "Glycosylation",
                     "Disulfide bond", "Cross-link"}

# PROSITE descriptions that mark a pattern as PTM-related.
PTM_KEYWORDS = ("phosphorylation", "glycosylation", "myristoylation",
                "amidation", "sulfation", "prenylation", "farnesylation",
                "geranylgeranylation", "palmitoylation", "acetylation",
                "methylation", "ubiquitination", "sumoylation",
                "gpi-anchor", "signal peptide", "propeptide")

# Map a thesis/PROSITE pattern description to a modification class, used
# to test whether a curated UniProt site supports a pattern hit.
CLASS_RULES = [
    ("phosphorylation", ("phospho", "kinase")),
    ("glycosylation", ("glycosylation", "glyco")),
    ("myristoylation", ("myristoyl",)),
    ("amidation", ("amidation",)),
    ("sulfation", ("sulfation", "sulphation")),
    ("lipidation", ("prenyl", "farnesyl", "geranylgeranyl", "palmitoyl",
                    "lipid")),
    ("methylation", ("methyl",)),
    ("acetylation", ("acetyl",)),
    ("citrullination", ("citrullin",)),
]


def mod_class(text):
    t = (text or "").lower()
    for cls, keys in CLASS_RULES:
        if any(k in t for k in keys):
            return cls
    return "other"


def fetch_uniprot_ptms(acc):
    url = UNIPROT_URL.format(acc=acc)
    req = urllib.request.Request(url, headers={"User-Agent": "tbi-structural-reanalysis/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        payload = json.loads(r.read())
    (DATA / f"uniprot_ptm_{acc}.json").write_text(json.dumps(payload))
    rows = []
    for f in payload.get("features", []):
        if f["type"] not in PTM_FEATURE_TYPES:
            continue
        loc = f["location"]
        ev = f.get("evidences", [])
        rows.append({
            "feature_type": f["type"],
            "start": loc["start"]["value"], "end": loc["end"]["value"],
            "description": f.get("description", ""),
            "evidence_codes": ";".join(sorted({e["evidenceCode"] for e in ev})),
            "evidence_sources": ";".join(sorted(
                {f"{e.get('source','')}:{e.get('id','')}" for e in ev})),
        })
    return rows


def prosite_ptm_hits(sequences):
    entries = motifs_mod.parse_prosite((DATA / "prosite.dat").read_text(errors="ignore"))
    rows = []
    for e in entries:
        desc = (e.get("description") or "").lower()
        if not any(k in desc for k in PTM_KEYWORDS):
            continue
        try:
            rx = re.compile(motifs_mod.prosite_to_regex(e["pattern"]))
        except re.error:
            continue
        for name, seq in sequences.items():
            for m in rx.finditer(seq):
                rows.append({"protein": name, "pattern_id": e["id"],
                             "accession": e.get("accession"),
                             "description": e.get("description"),
                             "start": m.start() + 1, "end": m.end(),
                             "matched": m.group(0)})
    return rows


def sequon_hits(sequences):
    """N-glycosylation sequons N-X-[ST], X != P. Pattern prediction only."""
    rows = []
    for name, seq in sequences.items():
        for m in re.finditer(r"N[^P][ST]", seq):
            rows.append({"protein": name, "pattern_id": "N-GLYC-SEQUON",
                         "accession": "sequon-scan",
                         "description": "N-glycosylation sequon (N-X-S/T)",
                         "start": m.start() + 1, "end": m.end(),
                         "matched": m.group(0)})
    return rows


def parse_thesis_motifscan():
    """Extract MotifScan PTM-pattern rows from the thesis motifs table.

    The table stacks one section per protein (header row starting with
    the RefSeq accession); MotifScan occupies the first two columns
    (Position, freq_pat). Returns {protein: [(start, end, pattern)]}.
    """
    path = next((RESULTS / "thesis_tables").glob("motifs_*.csv"), None)
    out = {}
    if path is None:
        return out
    current = None
    acc_to_name = {v["refseq"]: k for k, v in PROTEINS.items()}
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
            if current is None or len(row) < 2:
                continue
            m = re.match(r"(?:Pos:)?\s*(\d+)\s*[-…]+\s*(\d+)", first)
            pat = row[1].strip()
            if m and pat and any(k in pat.lower() for k in
                                 ("phosphorylation", "glycosylation",
                                  "myristoylation", "amidation",
                                  "sulfation")):
                out.setdefault(current, []).append(
                    (int(m.group(1)), int(m.group(2)), pat))
    return out


def classify_thesis_hits(thesis_hits, curated, pattern_hits):
    """Verdict per thesis MotifScan PTM-pattern row."""
    verdicts = []
    for name, hits in thesis_hits.items():
        cur = curated.get(name, [])
        pat = pattern_hits.get(name, [])
        for (s, e, desc) in hits:
            cls = mod_class(desc)
            supported = any(
                mod_class(c["description"]) == cls
                and abs(c["start"] - s) <= 3 for c in cur)
            reproduced = any(
                mod_class(p["description"]) == cls
                and not (p["end"] < s or p["start"] > e) for p in pat)
            verdict = ("supported" if supported else
                       "pattern-only" if reproduced else "not-reproduced")
            verdicts.append({"protein": name, "thesis_start": s,
                             "thesis_end": e, "thesis_pattern": desc,
                             "mod_class": cls, "verdict": verdict})
    return verdicts


def main():
    ensure_dirs()
    sequences = {r.id.split("|")[0]: str(r.seq)
                 for r in SeqIO.parse(DATA / "sequences.fasta", "fasta")}

    curated, all_rows = {}, []
    for name, meta in PROTEINS.items():
        rows = fetch_uniprot_ptms(meta["uniprot"])
        curated[name] = rows
        for r in rows:
            all_rows.append({"protein": name, "source": "uniprot_curated",
                             "mod_class": mod_class(r["description"]), **r,
                             "pattern_id": "", "matched": ""})
        print(name, "curated PTM features:", len(rows))

    pattern_rows = prosite_ptm_hits(sequences) + sequon_hits(sequences)
    pattern_by_protein = {}
    for r in pattern_rows:
        pattern_by_protein.setdefault(r["protein"], []).append(r)
        all_rows.append({"protein": r["protein"], "source": "pattern_prediction",
                         "feature_type": "PROSITE/sequon pattern",
                         "start": r["start"], "end": r["end"],
                         "description": r["description"],
                         "evidence_codes": "", "evidence_sources": "",
                         "mod_class": mod_class(r["description"]),
                         "pattern_id": r["pattern_id"],
                         "matched": r["matched"]})
    for name in PROTEINS:
        print(name, "PTM pattern hits:", len(pattern_by_protein.get(name, [])))

    thesis_hits = parse_thesis_motifscan()
    verdicts = classify_thesis_hits(thesis_hits, curated, pattern_by_protein)
    for v in verdicts:
        all_rows.append({"protein": v["protein"], "source": "thesis_motifscan",
                         "feature_type": "thesis pattern claim",
                         "start": v["thesis_start"], "end": v["thesis_end"],
                         "description": v["thesis_pattern"],
                         "evidence_codes": "", "evidence_sources": "",
                         "mod_class": v["mod_class"], "pattern_id": "",
                         "matched": v["verdict"]})

    fields = ["protein", "source", "feature_type", "start", "end",
              "description", "mod_class", "evidence_codes",
              "evidence_sources", "pattern_id", "matched"]
    with open(RESULTS / "ptm_sites.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(all_rows)

    summary = []
    for name in PROTEINS:
        cur = curated[name]
        exp = [c for c in cur if "ECO:0000269" in c["evidence_codes"]]
        ver = [v for v in verdicts if v["protein"] == name]
        summary.append({
            "protein": name,
            "thesis_ptm_count": THESIS[name]["ptms"],
            "uniprot_curated_sites": len(cur),
            "uniprot_experimental_sites": len(exp),
            "pattern_prediction_hits": len(pattern_by_protein.get(name, [])),
            "thesis_motifscan_rows": len(ver),
            "thesis_supported": sum(1 for v in ver if v["verdict"] == "supported"),
            "thesis_pattern_only": sum(1 for v in ver if v["verdict"] == "pattern-only"),
            "thesis_not_reproduced": sum(1 for v in ver if v["verdict"] == "not-reproduced"),
        })
        print(summary[-1])
    with open(RESULTS / "ptm_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    return summary


if __name__ == "__main__":
    main()
