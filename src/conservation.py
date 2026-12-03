"""Sequence conservation from mammalian ortholog alignments.

Reviewed (Swiss-Prot) mammalian orthologs are fetched from UniProt REST
(taxonomy 40674 Mammalia, capped at 40 sequences per protein including the
human sequence), aligned with MAFFT (--auto), and per-column Shannon
entropy (bits, log2) is computed over non-gap residues. Entropy is mapped
back to human-sequence positions. Low-entropy regions are contiguous runs
of >= 5 residues with entropy < 0.2 bits (gaps in the human sequence break
a run). The thesis used BioEdit/ClustalW on BLAST-retrieved homologs, so
the sequence sets differ; the check is whether the same regions emerge as
conserved.
"""
import csv
import json
import math
import subprocess
import urllib.parse
import urllib.request
from collections import Counter

from Bio import SeqIO
from io import StringIO

from common import DATA, PROTEINS, RESULTS, ensure_dirs

SEARCH = ("https://rest.uniprot.org/uniprotkb/search?query={q}"
          "&format=fasta&size=250")
GENE_QUERY = {"GFAP": "GFAP", "S100B": "S100B", "UCHL1": "UCHL1"}


def fetch_fasta(url):
    req = urllib.request.Request(url, headers={"User-Agent": "tbi-structural-reanalysis/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read().decode()


def fetch_orthologs(name, human_uniprot):
    # Human reference fetched directly by accession (guaranteed present).
    human_text = fetch_fasta(f"https://rest.uniprot.org/uniprotkb/{human_uniprot}.fasta")
    human = list(SeqIO.parse(StringIO(human_text), "fasta"))
    q = f"(gene:{GENE_QUERY[name]}) AND (taxonomy_id:40674)"
    url = SEARCH.format(q=urllib.parse.quote(q))
    records = list(SeqIO.parse(StringIO(fetch_fasta(url)), "fasta"))
    others = [r for r in records if human_uniprot not in r.id]
    # prefer reviewed (sp|) entries, then length filter within 20% of human
    others.sort(key=lambda r: (0 if r.id.startswith("sp|") else 1, r.id))
    hlen = len(human[0].seq)
    others = [r for r in others if abs(len(r.seq) - hlen) <= 0.2 * hlen]
    chosen = human + others[:39]
    return chosen, url


def run_mafft(records, name):
    raw = DATA / f"{name}_orthologs.fasta"
    aln = DATA / f"{name}_orthologs.aln.fasta"
    SeqIO.write(records, raw, "fasta")
    subprocess.run(["mafft", "--auto", "--quiet", str(raw)],
                   stdout=open(aln, "w"), check=True)
    return list(SeqIO.parse(aln, "fasta"))


def entropy_bits(column):
    residues = [c for c in column if c not in "-X"]
    if not residues:
        return None
    n = len(residues)
    return -sum((c / n) * math.log2(c / n) for c in Counter(residues).values())


def analyse(name, human_uniprot):
    records, url = fetch_orthologs(name, human_uniprot)
    aln = run_mafft(records, name)
    human_row = next(r for r in aln if human_uniprot in r.id)
    rows = []
    pos = 0
    for col_idx in range(aln[0].__len__()):
        h = str(human_row.seq)[col_idx]
        if h == "-":
            continue
        pos += 1
        column = [str(r.seq)[col_idx] for r in aln]
        rows.append({"protein": name, "position": pos, "residue": h,
                     "entropy_bits": round(entropy_bits(column), 4),
                     "n_sequences": len(aln)})
    # low-entropy regions: runs >=5 with entropy < 0.2
    regions, start = [], None
    for i, r in enumerate(rows + [{"entropy_bits": 9}]):
        if r["entropy_bits"] < 0.2 and start is None:
            start = i
        elif r["entropy_bits"] >= 0.2 and start is not None:
            if i - start >= 5:
                seg = rows[start:i]
                regions.append({"protein": name, "start": seg[0]["position"],
                                "end": seg[-1]["position"],
                                "mean_entropy": round(sum(s["entropy_bits"] for s in seg) / len(seg), 4)})
            start = None
    meta = {"protein": name, "n_orthologs": len(records), "query_url": url,
            "accessions": [r.id for r in records]}
    return rows, regions, meta


def main():
    ensure_dirs()
    all_rows, all_regions, metas = [], [], []
    for name, meta in PROTEINS.items():
        rows, regions, m = analyse(name, meta["uniprot"])
        all_rows.extend(rows)
        all_regions.extend(regions)
        metas.append(m)
        print(name, "orthologs:", m["n_orthologs"], "regions:", regions)
    with open(RESULTS / "conservation_per_residue.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0]))
        w.writeheader()
        w.writerows(all_rows)
    with open(RESULTS / "conserved_regions.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["protein", "start", "end", "mean_entropy"])
        w.writeheader()
        w.writerows(all_regions)
    (DATA / "orthologs_provenance.json").write_text(json.dumps(metas, indent=2))
    return all_rows, all_regions


if __name__ == "__main__":
    main()
