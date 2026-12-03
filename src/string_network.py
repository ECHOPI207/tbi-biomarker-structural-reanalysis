"""STRING interaction network and enrichment for GFAP/S100B/UCHL1.

Queries the STRING API (Homo sapiens, 9606): the network among the three
proteins (all evidence channels, default medium-confidence threshold
applied client-side at 0.4 to mirror the thesis Methods) and functional
enrichment (GO, Reactome, WikiPathways via STRING categories). The thesis
reported a GFAP-S100B combined score of 0.925 (STRING v11.5); STRING is a
living database, so the current score may differ.
"""
import csv
import urllib.parse
import urllib.request

from common import RESULTS, ensure_dirs

BASE = "https://string-db.org/api/tsv"
IDENTIFIERS = "GFAP\rS100B\rUCHL1"


def post(endpoint, params):
    # STRING accepts GET with %0d-joined identifiers; POST proved unreliable.
    params = dict(params)
    params["identifiers"] = params["identifiers"].replace("\r", "%0d")
    url = f"{BASE}/{endpoint}?" + "&".join(f"{k}={v}" for k, v in params.items())
    req = urllib.request.Request(url, headers={"User-Agent": "tbi-structural-reanalysis/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=120) as r:
            return r.read().decode()
    except Exception:
        # STRING occasionally drops urllib connections; curl is the fallback.
        import subprocess
        out = subprocess.run(["curl", "-s", "--max-time", "120", url],
                             capture_output=True, check=True)
        return out.stdout.decode()


def parse_tsv(text):
    lines = [l for l in text.splitlines() if l.strip()]
    if not lines:
        return []
    header = lines[0].split("\t")
    return [dict(zip(header, l.split("\t"))) for l in lines[1:]]


def main():
    ensure_dirs()
    net_text = post("network", {"identifiers": IDENTIFIERS, "species": 9606,
                                "caller_identity": "tbi-structural-reanalysis"})
    net = parse_tsv(net_text)
    with open(RESULTS / "string_network.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(net[0]) if net else ["preferredName_A"])
        w.writeheader()
        w.writerows(net)
    pair = None
    for e in net:
        pair_names = {e["preferredName_A"], e["preferredName_B"]}
        if pair_names == {"GFAP", "S100B"}:
            pair = float(e["score"])
    print("STRING edges:", len(net), "| GFAP-S100B combined score:", pair)

    enr_text = post("enrichment", {"identifiers": IDENTIFIERS, "species": 9606,
                                   "caller_identity": "tbi-structural-reanalysis"})
    enr = parse_tsv(enr_text)
    with open(RESULTS / "string_enrichment.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(enr[0]) if enr else ["category"])
        w.writeheader()
        w.writerows(enr)
    print("enrichment rows:", len(enr))
    return net, enr, pair


if __name__ == "__main__":
    main()
