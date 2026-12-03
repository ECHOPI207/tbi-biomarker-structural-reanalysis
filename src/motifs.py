"""PROSITE pattern scan of the three sequences.

prosite.dat is downloaded from EBI/Expasy, PA pattern lines are converted
to regular expressions (PROSITE syntax: [ABC] allowed set, {ABC} excluded
set, x any residue, (n) / (n,m) repetition, < > terminal anchors), and
each sequence is scanned for matches. Pattern hits are reported with
positions. Note: PROSITE patterns are short functional-site signatures;
counts are not directly comparable to the thesis motif counts, which
combined PROSITE, MEME and other servers.
"""
import csv
import re
import urllib.request

from Bio import SeqIO

from common import DATA, RESULTS, ensure_dirs

URL = "https://ftp.expasy.org/databases/prosite/prosite.dat"


def prosite_to_regex(pattern: str) -> str:
    p = pattern.strip().rstrip(".")
    p = p.replace("-", "")
    p = p.replace("x", ".")
    p = re.sub(r"\((\d+),(\d+)\)", r"{\1,\2}", p)
    p = re.sub(r"\((\d+)\)", r"{\1}", p)
    p = p.replace("<", "^").replace(">", "$")
    p = p.replace("{", "[^").replace("}", "]")
    return p


def parse_prosite(text):
    entries, current = [], {}
    for line in text.splitlines():
        if line.startswith("ID   "):
            current = {"id": line[5:].split(";")[0].strip()}
        elif line.startswith("AC   "):
            current["accession"] = line[5:].split(";")[0].strip()
        elif line.startswith("DE   "):
            current["description"] = line[5:].strip()
        elif line.startswith("PA   "):
            current.setdefault("pattern", "")
            current["pattern"] += line[5:].strip()
        elif line.startswith("//"):
            if "pattern" in current:
                entries.append(current)
            current = {}
    return entries


def main():
    ensure_dirs()
    dest = DATA / "prosite.dat"
    if not dest.exists():
        req = urllib.request.Request(URL, headers={"User-Agent": "tbi-structural-reanalysis/1.0"})
        with urllib.request.urlopen(req, timeout=180) as r, open(dest, "wb") as out:
            while True:
                chunk = r.read(1 << 20)
                if not chunk:
                    break
                out.write(chunk)
    entries = parse_prosite(dest.read_text(errors="ignore"))
    sequences = {r.id.split("|")[0]: str(r.seq)
                 for r in SeqIO.parse(DATA / "sequences.fasta", "fasta")}
    rows = []
    for e in entries:
        try:
            rx = re.compile(prosite_to_regex(e["pattern"]))
        except re.error:
            continue
        for name, seq in sequences.items():
            for m in rx.finditer(seq):
                rows.append({"protein": name, "prosite_id": e["id"],
                             "accession": e.get("accession"),
                             "description": e.get("description"),
                             "start": m.start() + 1, "end": m.end(),
                             "matched": m.group(0)})
    with open(RESULTS / "prosite_hits.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else
                           ["protein", "prosite_id", "accession", "description",
                            "start", "end", "matched"])
        w.writeheader()
        w.writerows(rows)
    from collections import Counter
    print("patterns parsed:", len(entries), "| hits per protein:", Counter(r["protein"] for r in rows))
    return rows


if __name__ == "__main__":
    main()
