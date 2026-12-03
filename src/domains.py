"""Domain annotation from the InterPro REST API.

For each UniProt accession, all InterPro member-database signatures
(Pfam, CDD, PROSITE, SMART, SUPERFAMILY, ...) are tabulated with match
coordinates and E-values, then compared with the domains reported in
the thesis (GFAP pfam00038/pfam04732; S100B cd05027; UCHL-1 cd09616).
"""
import csv
import json
import urllib.request

from common import DATA, PROTEINS, RESULTS, THESIS, ensure_dirs

API = "https://www.ebi.ac.uk/interpro/api/entry/all/protein/uniprot/{acc}/?page_size=200"


def _norm_acc(acc: str) -> str:
    """Normalize Pfam accessions: thesis 'pfam00038' == InterPro 'PF00038'."""
    a = acc.lower()
    return "pf" + a[4:] if a.startswith("pfam") else a


def fetch(acc):
    req = urllib.request.Request(API.format(acc=acc),
                                 headers={"User-Agent": "tbi-structural-reanalysis/1.0",
                                          "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read().decode())


def main():
    ensure_dirs()
    rows = []
    for name, meta in PROTEINS.items():
        payload = fetch(meta["uniprot"])
        (DATA / f"interpro_{meta['uniprot']}.json").write_text(json.dumps(payload))
        for entry in payload.get("results", []):
            md = entry["metadata"]
            for loc in entry.get("proteins", [{}])[0].get("entry_protein_locations", []):
                for frag in loc.get("fragments", []):
                    rows.append({
                        "protein": name,
                        "database": md.get("source_database"),
                        "accession": md.get("accession"),
                        "signature_name": md.get("name"),
                        "type": md.get("type"),
                        "start": frag.get("start"), "end": frag.get("end"),
                        "evalue": loc.get("evalue"),
                        "in_thesis": _norm_acc(md.get("accession", ""))
                        in [_norm_acc(d) for d in THESIS[name]["domains"]],
                    })
        hits = [r for r in rows if r["protein"] == name]
        print(name, len(hits), "signature matches;",
              "thesis domains found:", [r["accession"] for r in hits if r["in_thesis"]])
    with open(RESULTS / "domain_hits.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return rows


if __name__ == "__main__":
    main()
