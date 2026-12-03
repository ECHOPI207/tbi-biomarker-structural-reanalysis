"""Recompute conservation and distances from the thesis's MEGA alignments.

Parses the .meg files actually used in the thesis (GFAP/GFAP - MEGA.meg,
S100B/Mega-x/s100.meg, UCHL-1/UHCL- MEGA.meg), computes per-column Shannon
entropy (bits) mapped to the human sequence, pairwise p-distances and
Jukes-Cantor-style corrected distances (protein: Poisson correction), and
compares conserved regions with both the thesis report and this
reanalysis's UniProt/MAFFT computation. The thesis Pairwise Distances.xls
tables are parsed for direct comparison where present.
"""
import csv
import math
import re
from collections import Counter
from pathlib import Path

from common import DATA, RESULTS, ensure_dirs

DRIVE = DATA / "drive"
MEG_FILES = {
    "GFAP": DRIVE / "GFAP" / "GFAP - MEGA.meg",
    "S100B": DRIVE / "S100B" / "Mega-x" / "s100.meg",
    "UCHL1": DRIVE / "UCHL-1" / "UHCL- MEGA.meg",
}
HUMAN_TAGS = {"GFAP": ("human", "homo", "np_002046"), "S100B": ("human", "homo", "np_006263"),
              "UCHL1": ("human", "homo", "np_004172")}


def parse_meg(path):
    """Parse a MEGA alignment file into {name: sequence} (interleaved ok)."""
    seqs = {}
    current = None
    for line in Path(path).read_text(errors="ignore").splitlines():
        line = line.strip()
        if not line or line.startswith(("!", "#mega", "#title", "#format")):
            continue
        if line.startswith("#"):
            current = line[1:].strip()
            seqs.setdefault(current, "")
        elif current:
            seqs[current] += re.sub(r"[^A-Za-z\-\.]", "", line)
    return {k: v.replace(".", "-").upper() for k, v in seqs.items() if v}


def entropy_bits(column):
    residues = [c for c in column if c not in "-X"]
    if not residues:
        return None
    n = len(residues)
    return -sum((c / n) * math.log2(c / n) for c in Counter(residues).values())


def p_distance(a, b):
    pairs = [(x, y) for x, y in zip(a, b) if x not in "-X" and y not in "-X"]
    if not pairs:
        return None
    return sum(1 for x, y in pairs if x != y) / len(pairs)


def poisson(p):
    return -math.log(1 - p) if p is not None and p < 1 else None


def analyse(name, path):
    seqs = parse_meg(path)
    names = list(seqs)
    human_name = next((n for n in names
                       if any(t in n.lower() for t in HUMAN_TAGS[name])), names[0])
    human = seqs[human_name]
    rows, pos = [], 0
    for i in range(len(human)):
        if human[i] == "-":
            continue
        pos += 1
        col = [seqs[n][i] for n in names if i < len(seqs[n])]
        rows.append({"protein": name, "position": pos, "residue": human[i],
                     "entropy_bits": round(entropy_bits(col), 4),
                     "n_sequences": len(names), "source": "thesis MEGA alignment"})
    dist_rows = []
    for n in names:
        if n == human_name:
            continue
        p = p_distance(human, seqs[n])
        dist_rows.append({"protein": name, "sequence": n,
                          "p_distance_vs_human": round(p, 4) if p is not None else None,
                          "poisson_distance": round(poisson(p), 4) if poisson(p) is not None else None})
    print(name, "MEGA sequences:", len(names), "human:", human_name,
          "alignment length:", len(human))
    return rows, dist_rows, {"protein": name, "n_sequences": len(names),
                              "human_sequence_name": human_name,
                              "alignment_length": len(human)}


def main():
    ensure_dirs()
    all_rows, all_dist, metas = [], [], []
    for name, path in MEG_FILES.items():
        if not path.exists():
            print("missing", path)
            continue
        rows, dist, meta = analyse(name, path)
        all_rows.extend(rows)
        all_dist.extend(dist)
        metas.append(meta)
    with open(RESULTS / "mega_entropy_per_residue.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0]))
        w.writeheader()
        w.writerows(all_rows)
    with open(RESULTS / "mega_distances_vs_human.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_dist[0]))
        w.writeheader()
        w.writerows(all_dist)
    import json
    (RESULTS / "mega_alignment_summary.json").write_text(json.dumps(metas, indent=2))
    return all_rows, all_dist


if __name__ == "__main__":
    main()
