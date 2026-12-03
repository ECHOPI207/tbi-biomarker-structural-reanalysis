"""Download AlphaFold DB models for the three UniProt accessions.

Saves data/<UNIPROT>.pdb plus data/structures_provenance.json recording the
AlphaFold model version, creation date and mean pLDDT (from B-factors).
"""
import json
import urllib.request
from datetime import datetime, timezone

from Bio.PDB import PDBParser

from common import DATA, PROTEINS, ensure_dirs

API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"


def get_json(url):
    req = urllib.request.Request(url, headers={"User-Agent": "tbi-structural-reanalysis/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode())


def mean_plddt(pdb_path):
    structure = PDBParser(QUIET=True).get_structure("m", str(pdb_path))
    vals = [a.get_bfactor() for a in structure.get_atoms() if a.get_name() == "CA"]
    return sum(vals) / len(vals), len(vals)


def main():
    ensure_dirs()
    provenance = []
    for name, meta in PROTEINS.items():
        info = get_json(API.format(acc=meta["uniprot"]))[0]
        pdb_url = info["pdbUrl"]
        dest = DATA / f"{meta['uniprot']}.pdb"
        req = urllib.request.Request(pdb_url, headers={"User-Agent": "tbi-structural-reanalysis/1.0"})
        with urllib.request.urlopen(req, timeout=120) as r:
            dest.write_bytes(r.read())
        plddt, n_ca = mean_plddt(dest)
        provenance.append({
            "protein": name, "uniprot": meta["uniprot"],
            "alphafold_model_version": info.get("latestVersion"),
            "model_created_date": info.get("modelCreatedDate"),
            "pdb_url": pdb_url, "n_ca_atoms": n_ca,
            "mean_plddt": round(plddt, 2),
            "retrieved_utc": datetime.now(timezone.utc).isoformat(),
        })
        print(name, meta["uniprot"], "v", info.get("latestVersion"),
              "CA:", n_ca, "mean pLDDT:", round(plddt, 2))
    (DATA / "structures_provenance.json").write_text(json.dumps(provenance, indent=2))
    return provenance


if __name__ == "__main__":
    main()
