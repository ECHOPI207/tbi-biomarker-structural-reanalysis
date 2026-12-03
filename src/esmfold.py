"""ESMFold models vs AlphaFold models: an independent-method agreement test.

The thesis's TM-scores > 0.99 compared top predicted models of the same
protein with each other. ESMFold (ESM Atlas fold API) is a genuinely
independent predictor (single-sequence language model, no MSA), so the
ESMFold-vs-AlphaFold TM-score is the honest modern version of that
agreement quantity: high TM means two unrelated methods converge on the
same fold; it still says nothing about agreement with experiment.

Folded here: S100B (92 aa), UCHL-1 (223 aa) full length, and GFAP —
full length (432 aa) is attempted first; the ESM Atlas API documents a
400-aa practical limit, so on failure the GFAP rod domain (residues
68-376, the PF00038 region) is folded and compared against the matching
AlphaFold residue range. The outcome is recorded either way.

Outputs: results/esmfold_comparison.csv (TM-score, RMSD, mean pLDDT both
models, per-residue pLDDT correlation, secondary-structure agreement)
and results/figures/esmfold_tm.png.
"""
import csv
import json
import urllib.error
import urllib.request

import numpy as np
from Bio import SeqIO
from tmtools import tm_align

from common import DATA, FIGURES, PROTEINS, RESULTS, ensure_dirs
import secondary_structure
import tmalign

API = "https://api.esmatlas.com/foldSequence/v1/pdb/"
GFAP_ROD = (68, 376)


def fold(seq, label, attempts=3):
    """POST the sequence to the ESM Atlas fold API via curl.

    curl is used instead of urllib because the API's chunked responses
    intermittently truncate under urllib (IncompleteRead); curl handles
    the transfer reliably. Retries are bounded and every outcome is
    recorded in the provenance file.
    """
    import subprocess
    last = "no attempt"
    for i in range(attempts):
        proc = subprocess.run(
            ["curl", "-sS", "-X", "POST", "--data-binary", seq,
             "-w", "\nHTTP:%{http_code}", "--max-time", "600", API],
            capture_output=True, text=True)
        out = proc.stdout
        code = out.rsplit("HTTP:", 1)[-1].strip() if "HTTP:" in out else "?"
        body = out.rsplit("\nHTTP:", 1)[0]
        if code == "200" and body.startswith("HEADER"):
            return body, f"HTTP 200 (attempt {i + 1})"
        last = f"HTTP {code}: {(body or proc.stderr)[:200]}"
    return None, last


def plddt_by_residue(pdb_path):
    """CA B-factor per residue, normalised to the 0-100 pLDDT scale.

    AlphaFold DB PDBs store pLDDT on 0-100; ESM Atlas PDBs store it on
    0-1. Values are rescaled when the maximum is <= 1.5 so both models
    are compared on one scale.
    """
    vals = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                vals[int(line[22:26])] = float(line[60:66])
    if vals and max(vals.values()) <= 1.5:
        vals = {k: v * 100.0 for k, v in vals.items()}
    return vals


def ss_string(pdb_path):
    residues = secondary_structure.load_backbone(pdb_path)
    hs = secondary_structure.place_hydrogens(residues)
    bonds = secondary_structure.find_hbonds(residues, hs)
    ss = secondary_structure.assign(residues, bonds)
    return {residues[i][0]: ss[i] for i in range(len(ss))}


def compare(name, esm_path, res_range=None):
    meta = PROTEINS[name]
    af_path = DATA / f"{meta['uniprot']}.pdb"
    ca_e, seq_e = tmalign.ca_coords_and_seq_from(esm_path) \
        if hasattr(tmalign, "ca_coords_and_seq_from") else (None, None)
    if ca_e is None:
        ca_e, seq_e = _ca(esm_path)
    ca_a, seq_a = _ca(af_path)
    if res_range:
        lo, hi = res_range
        ca_a, seq_a = ca_a[lo - 1:hi], seq_a[lo - 1:hi]
    res = tm_align(ca_e, ca_a, seq_e, seq_a)
    pe, pa = plddt_by_residue(esm_path), plddt_by_residue(af_path)
    if res_range:
        pa = {k - res_range[0] + 1: v for k, v in pa.items()
              if res_range[0] <= k <= res_range[1]}
    common = sorted(set(pe) & set(pa))
    corr = float(np.corrcoef([pe[k] for k in common],
                             [pa[k] for k in common])[0, 1])
    se, sa = ss_string(esm_path), ss_string(af_path)
    if res_range:
        sa = {k - res_range[0] + 1: v for k, v in sa.items()
              if res_range[0] <= k <= res_range[1]}
    both = sorted(set(se) & set(sa))
    agree = sum(1 for k in both if se[k] == sa[k]) / len(both)
    return {
        "protein": name,
        "residue_range": f"{res_range[0]}-{res_range[1]}" if res_range else "full",
        "n_residues": len(seq_e),
        "tm_score_norm_esmfold": round(float(res.tm_norm_chain1), 4),
        "tm_score_norm_alphafold": round(float(res.tm_norm_chain2), 4),
        "rmsd": round(float(res.rmsd), 3),
        "mean_plddt_esmfold": round(float(np.mean(list(pe.values()))), 2),
        "mean_plddt_alphafold": round(float(np.mean(list(pa.values()))), 2),
        "plddt_correlation": round(corr, 3),
        "ss_agreement_pct": round(100 * agree, 2),
    }


def _ca(pdb_path):
    from Bio.PDB import PDBParser
    structure = PDBParser(QUIET=True).get_structure("m", str(pdb_path))
    coords, seq = [], []
    for res in structure.get_residues():
        if res.id[0] == " " and "CA" in res:
            coords.append(res["CA"].get_coord())
            seq.append(tmalign.AA3TO1[res.get_resname()])
    return np.array(coords), "".join(seq)


def make_figure(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labels = [f"{r['protein']}\n({r['residue_range']})" for r in rows]
    tm = [r["tm_score_norm_alphafold"] for r in rows]
    pe = [r["mean_plddt_esmfold"] for r in rows]
    pa = [r["mean_plddt_alphafold"] for r in rows]
    x = np.arange(len(rows))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.2))
    ax1.bar(x, tm, color="#8b5cf6", edgecolor="#0d0a1a")
    ax1.axhline(0.5, color="#2dd4bf", ls="--", lw=1.2, label="same-fold threshold (0.5)")
    ax1.set_xticks(x, labels)
    ax1.set_ylabel("TM-score (ESMFold vs AlphaFold)")
    ax1.set_ylim(0, 1.05)
    ax1.legend(frameon=False, fontsize=8)
    for i, v in enumerate(tm):
        ax1.text(i, v + 0.02, f"{v:.3f}", ha="center", fontsize=9)
    w = 0.38
    ax2.bar(x - w / 2, pa, w, label="AlphaFold", color="#5e17eb")
    ax2.bar(x + w / 2, pe, w, label="ESMFold", color="#2dd4bf")
    ax2.set_xticks(x, labels)
    ax2.set_ylabel("Mean pLDDT")
    ax2.set_ylim(0, 105)
    ax2.legend(frameon=False, fontsize=8)
    fig.suptitle("Independent-method agreement: ESMFold vs AlphaFold DB v6")
    fig.tight_layout()
    fig.savefig(FIGURES / "esmfold_tm.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    ensure_dirs()
    sequences = {r.id.split("|")[0]: str(r.seq)
                 for r in SeqIO.parse(DATA / "sequences.fasta", "fasta")}
    provenance, rows = {}, []
    jobs = [("S100B", sequences["S100B"], None),
            ("UCHL1", sequences["UCHL1"], None)]
    gfap_pdb, gfap_status = fold(sequences["GFAP"], "GFAP full")
    provenance["GFAP_full"] = gfap_status
    print("GFAP full-length fold:", gfap_status)
    if gfap_pdb:
        jobs.append(("GFAP", sequences["GFAP"], None))
        (DATA / "esmfold_GFAP.pdb").write_text(gfap_pdb)
    else:
        lo, hi = GFAP_ROD
        jobs.append(("GFAP", sequences["GFAP"][lo - 1:hi], GFAP_ROD))
    for name, seq, res_range in jobs:
        path = DATA / f"esmfold_{name}.pdb"
        if name == "GFAP" and res_range:
            pdb, status = fold(seq, "GFAP rod")
            provenance["GFAP_rod"] = status
            print("GFAP rod fold:", status)
            if pdb:
                path.write_text(pdb)
        elif not path.exists():
            pdb, status = fold(seq, name)
            provenance[name] = status
            print(name, "fold:", status)
            if pdb:
                path.write_text(pdb)
        if path.exists():
            row = compare(name, path, res_range)
            rows.append(row)
            print(row)
    (DATA / "esmfold_provenance.json").write_text(json.dumps(provenance, indent=2))
    if not rows:
        raise SystemExit("ESMFold: no model could be folded; see "
                         "data/esmfold_provenance.json")
    with open(RESULTS / "esmfold_comparison.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    make_figure(rows)
    return rows


if __name__ == "__main__":
    main()
