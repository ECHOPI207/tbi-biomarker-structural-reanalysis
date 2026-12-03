"""Generate the result figures (matplotlib, PNG at 200 dpi)."""
import csv
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import FIGURES, PROTEINS, RESULTS, THESIS, ensure_dirs


def read_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def ss_figure():
    ss = {r["protein"]: r for r in read_csv(RESULTS / "secondary_structure_summary.csv")}
    names = list(PROTEINS)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.6), sharey=True)
    for ax, comp, key in zip(axes, ("Helix", "Strand", "Coil"),
                             ("helix_pct", "strand_pct", "coil_pct")):
        tkey = key.replace("_pct", "")
        x = np.arange(len(names))
        ax.bar(x - 0.2, [THESIS[n][tkey] for n in names], 0.4, label="Thesis")
        ax.bar(x + 0.2, [float(ss[n][key]) for n in names], 0.4, label="Recomputed")
        ax.set_xticks(x, names)
        ax.set_title(f"{comp} %")
        ax.set_ylim(0, 100)
    axes[0].set_ylabel("% of residues")
    axes[0].legend()
    fig.suptitle("Secondary structure: thesis (PredictProtein) vs recomputed (DSSP-lite on AlphaFold)")
    fig.tight_layout()
    fig.savefig(FIGURES / "secondary_structure_comparison.png", dpi=200)
    plt.close(fig)


def rsasa_figure():
    rows = read_csv(RESULTS / "sasa_per_residue.csv")
    fig, axes = plt.subplots(3, 1, figsize=(11, 6), sharex=False)
    for ax, name in zip(axes, PROTEINS):
        sub = [r for r in rows if r["protein"] == name]
        pos = [int(r["position"]) for r in sub]
        val = [float(r["rsasa"]) for r in sub]
        ax.plot(pos, val, lw=0.8)
        ax.axhline(0.25, color="r", ls="--", lw=0.8, label="burial threshold 0.25")
        ax.set_ylabel("rSASA")
        ax.set_title(f"{name} per-residue relative SASA (AlphaFold model)")
        ax.legend(loc="upper right", fontsize=8)
    axes[-1].set_xlabel("Residue position")
    fig.tight_layout()
    fig.savefig(FIGURES / "rsasa_tracks.png", dpi=200)
    plt.close(fig)


def ramachandran_figure():
    rows = read_csv(RESULTS / "ramachandran_per_residue.csv")
    fig, axes = plt.subplots(1, 3, figsize=(12, 4))
    for ax, name in zip(axes, PROTEINS):
        sub = [r for r in rows if r["protein"] == name]
        for region, color in (("favoured", "tab:green"), ("allowed", "tab:orange"),
                              ("outlier", "tab:red")):
            pts = [(float(r["phi"]), float(r["psi"])) for r in sub if r["region"] == region]
            if pts:
                ax.scatter([p[0] for p in pts], [p[1] for p in pts], s=8, c=color, label=region)
        ax.set_xlim(-180, 180)
        ax.set_ylim(-180, 180)
        ax.set_xlabel("phi")
        ax.set_ylabel("psi")
        ax.set_title(name)
        ax.legend(fontsize=7)
    fig.suptitle("Ramachandran plots (AlphaFold models, rectangular region approximations)")
    fig.tight_layout()
    fig.savefig(FIGURES / "ramachandran.png", dpi=200)
    plt.close(fig)


def entropy_figure():
    rows = read_csv(RESULTS / "conservation_per_residue.csv")
    fig, axes = plt.subplots(3, 1, figsize=(11, 6))
    for ax, name in zip(axes, PROTEINS):
        sub = [r for r in rows if r["protein"] == name]
        ax.plot([int(r["position"]) for r in sub],
                [float(r["entropy_bits"]) for r in sub], lw=0.8)
        ax.axhline(0.2, color="r", ls="--", lw=0.8)
        ax.set_ylabel("entropy (bits)")
        ax.set_title(f"{name} per-residue Shannon entropy (mammalian orthologs)")
    axes[-1].set_xlabel("Human residue position")
    fig.tight_layout()
    fig.savefig(FIGURES / "entropy_tracks.png", dpi=200)
    plt.close(fig)


def string_figure():
    net = read_csv(RESULTS / "string_network.csv")
    nodes = sorted({e["preferredName_A"] for e in net} | {e["preferredName_B"] for e in net})
    # simple circular layout
    pos = {n: (math.cos(2 * math.pi * i / len(nodes)), math.sin(2 * math.pi * i / len(nodes)))
           for i, n in enumerate(nodes)}
    fig, ax = plt.subplots(figsize=(6, 6))
    for e in net:
        a, b = pos[e["preferredName_A"]], pos[e["preferredName_B"]]
        ax.plot([a[0], b[0]], [a[1], b[1]], lw=3 * float(e["score"]), color="tab:blue", alpha=0.6)
        mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        ax.text(mid[0], mid[1], e["score"], fontsize=8, ha="center")
    for n, (x, y) in pos.items():
        ax.scatter([x], [y], s=400, color="tab:orange", zorder=3)
        ax.text(x, y, n, fontsize=9, ha="center", va="center", zorder=4)
    ax.set_axis_off()
    ax.set_title("STRING network (H. sapiens), edge label = combined score")
    fig.tight_layout()
    fig.savefig(FIGURES / "string_network.png", dpi=200)
    plt.close(fig)


def ranking_figure():
    path = RESULTS / "thesis_predictor_ranking.csv"
    if not path.exists():
        return
    rows = read_csv(path)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for ax, prot in zip(axes, ("GFAP", "S100B", "UCHL1")):
        sub = [r for r in rows if r["protein"] == prot]
        ax.barh([r["predictor"] for r in sub],
                [float(r["median_tm_vs_afdb"]) for r in sub])
        ax.set_title(f"{prot}: thesis models vs AlphaFold DB")
        ax.set_xlabel("median TM-score")
        ax.invert_yaxis()
    fig.suptitle("Thesis predictor ranking recomputed from thesis PDBs")
    fig.tight_layout()
    fig.savefig(FIGURES / "thesis_predictor_ranking.png", dpi=200)
    plt.close(fig)


def main():
    ensure_dirs()
    ss_figure()
    rsasa_figure()
    ramachandran_figure()
    entropy_figure()
    string_figure()
    ranking_figure()
    print("figures written to", FIGURES)


if __name__ == "__main__":
    main()
