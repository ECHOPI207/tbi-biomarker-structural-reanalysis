"""Download the three RefSeq protein sequences from NCBI E-utilities.

Saves data/sequences.fasta and data/sequences_provenance.json with the
accession, retrieval date (UTC) and source URL for each sequence.
"""
import json
import urllib.request
from datetime import datetime, timezone

from Bio import SeqIO
from io import StringIO

from common import DATA, PROTEINS, ensure_dirs

EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=protein&id={acc}&rettype=fasta&retmode=text")


def fetch_one(accession: str) -> str:
    req = urllib.request.Request(EFETCH.format(acc=accession),
                                 headers={"User-Agent": "tbi-structural-reanalysis/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode()


def main():
    ensure_dirs()
    records, provenance = [], []
    for name, meta in PROTEINS.items():
        text = fetch_one(meta["refseq"])
        rec = SeqIO.read(StringIO(text), "fasta")
        seq = str(rec.seq).replace("*", "")
        assert len(seq) == meta["expected_len"], (name, len(seq))
        rec.id = f"{name}|{meta['refseq']}|{meta['uniprot']}"
        rec.description = f"{name} {meta['refseq']} UniProt {meta['uniprot']}"
        rec.seq = rec.seq[:meta["expected_len"]]
        records.append(rec)
        provenance.append({
            "protein": name, "refseq": meta["refseq"], "uniprot": meta["uniprot"],
            "length": len(seq), "source_url": EFETCH.format(acc=meta["refseq"]),
            "retrieved_utc": datetime.now(timezone.utc).isoformat(),
            "ncbi_header": text.splitlines()[0],
        })
        print(name, meta["refseq"], len(seq), "aa")
    SeqIO.write(records, DATA / "sequences.fasta", "fasta")
    (DATA / "sequences_provenance.json").write_text(json.dumps(provenance, indent=2))
    return records


if __name__ == "__main__":
    main()
