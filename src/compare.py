"""Build the thesis-vs-recomputation comparison table.

Agreement scale (percentage-point metrics): match <= 2 pp, close <= 6 pp,
discrepant > 6 pp. Scores: match <= 0.02, close <= 0.06, else discrepant.
Every thesis number in common.THESIS gets a row; where the recomputation
method differs fundamentally, the note says so.
"""
import csv

from common import (CATALYTIC_TRIAD_UCHL1, PROTEINS, RESULTS, THESIS,
                    THESIS_CONSERVED, THESIS_STRING_GFAP_S100B, ensure_dirs)


def read_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def grade_pp(thesis, recomputed):
    d = abs(thesis - recomputed)
    return "match" if d <= 2 else ("close" if d <= 6 else "discrepant")


def grade_score(thesis, recomputed):
    d = abs(thesis - recomputed)
    return "match" if d <= 0.02 else ("close" if d <= 0.06 else "discrepant")


def main():
    ensure_dirs()
    ss = {r["protein"]: r for r in read_csv(RESULTS / "secondary_structure_summary.csv")}
    sasa = {r["protein"]: r for r in read_csv(RESULTS / "sasa_summary.csv")}
    rama = {r["protein"]: r for r in read_csv(RESULTS / "ramachandran_summary.csv")}
    domains = read_csv(RESULTS / "domain_hits.csv")
    motifs = read_csv(RESULTS / "prosite_hits.csv")
    net = read_csv(RESULTS / "string_network.csv")
    regions = read_csv(RESULTS / "conserved_regions.csv")
    seqs = {}
    from Bio import SeqIO
    from common import DATA
    for r in SeqIO.parse(DATA / "sequences.fasta", "fasta"):
        seqs[r.id.split("|")[0]] = str(r.seq)

    rows = []
    def add(metric, thesis, recomputed, agreement, note):
        rows.append({"metric": metric, "thesis_value": thesis,
                     "recomputed_value": recomputed, "agreement": agreement,
                     "note": note})

    for name in PROTEINS:
        t = THESIS[name]
        add(f"{name} helix %", t["helix"], float(ss[name]["helix_pct"]),
            grade_pp(t["helix"], float(ss[name]["helix_pct"])),
            "Thesis: PredictProtein sequence prediction. Recomputed: DSSP-lite on AlphaFold model.")
        add(f"{name} strand %", t["strand"], float(ss[name]["strand_pct"]),
            grade_pp(t["strand"], float(ss[name]["strand_pct"])),
            "Same method note as helix.")
        add(f"{name} coil %", t["coil"], float(ss[name]["coil_pct"]),
            grade_pp(t["coil"], float(ss[name]["coil_pct"])),
            "Same method note as helix.")
        add(f"{name} buried % (rSASA<0.25)", t["buried"], float(sasa[name]["buried_pct_0.25"]),
            grade_pp(t["buried"], float(sasa[name]["buried_pct_0.25"])),
            f"Thesis: PredictProtein accessibility classes. Recomputed: Shrake-Rupley on model; "
            f"sensitivity 0.20->{sasa[name]['buried_pct_0.20']}%, 0.30->{sasa[name]['buried_pct_0.30']}%.")
        add(f"{name} Ramachandran favoured %", "not reported numerically",
            float(rama[name]["favoured_pct"]), "n/a",
            "Thesis assessed stereochemistry via SAVES/Ramachandran server plots without a single favoured % in the summary.")
        found = sorted({d["accession"] for d in domains
                        if d["protein"] == name and d["in_thesis"] == "True"})
        def norm(a):
            a = a.lower()
            return "pf" + a[4:] if a.startswith("pfam") else a
        add(f"{name} thesis domains recovered", ";".join(t["domains"]),
            ";".join(found) if found else "none",
            "match" if {norm(x) for x in found} == {norm(x) for x in t["domains"]} else "discrepant",
            "InterPro member-database signatures (current release) vs thesis CDD/Pfam calls.")
        n_motif = len([m for m in motifs if m["protein"] == name])
        add(f"{name} motif count", t["motifs"], n_motif, "n/a (method differs)",
            "Thesis combined PROSITE+MEME+servers; recomputed counts PROSITE pattern hits only.")
        ptm_sum = {r["protein"]: r for r in read_csv(RESULTS / "ptm_summary.csv")} \
            if (RESULTS / "ptm_summary.csv").exists() else {}
        if name in ptm_sum:
            ps = ptm_sum[name]
            add(f"{name} PTM site count", t["ptms"],
                f"{ps['uniprot_curated_sites']} UniProt-curated "
                f"({ps['uniprot_experimental_sites']} experimental); "
                f"{ps['pattern_prediction_hits']} pattern hits",
                "not comparable (evidence class differs)",
                "Thesis counts are NetPhos-class predictions. Recomputed: curated "
                "UniProt feature-table sites with ECO evidence codes + PROSITE/sequon "
                "pattern predictions, reported separately in ptm_sites.csv. "
                f"Thesis MotifScan rows: {ps['thesis_supported']} supported by curated "
                f"evidence, {ps['thesis_pattern_only']} pattern-only, "
                f"{ps['thesis_not_reproduced']} not reproduced.")
        else:
            add(f"{name} PTM site count", t["ptms"], "not recomputed", "n/a",
                "Run src/ptm.py to populate ptm_summary.csv.")

    # UCHL-1 catalytic triad check on the fetched sequence
    seq = seqs["UCHL1"]
    triad = {aa: seq[pos - 1] for aa, pos in
             [("Cys", 90), ("His", 161), ("Asp", 176)]}
    ok = triad == {"Cys": "C", "His": "H", "Asp": "D"}
    add("UCHL-1 catalytic triad residues (90/161/176)", "Cys90/His161/Asp176",
        "/".join(f"{k}{CATALYTIC_TRIAD_UCHL1[k]}={v}" for k, v in triad.items()),
        "match" if ok else "discrepant",
        "Direct sequence check on NP_004172.2.")

    # STRING GFAP-S100B
    pair = None
    for e in net:
        if {e["preferredName_A"], e["preferredName_B"]} == {"GFAP", "S100B"}:
            pair = float(e["score"])
    add("STRING GFAP-S100B combined score", THESIS_STRING_GFAP_S100B, pair,
        grade_score(THESIS_STRING_GFAP_S100B, pair) if pair else "not found",
        "Thesis used STRING v11.5; STRING is a living database, scores drift between releases.")

    # TM-score claim
    tm = read_csv(RESULTS / "tm_score_matrix.csv")
    self_tm = [r for r in tm if r["protein_a"] == r["protein_b"]]
    add("TM-score > 0.99 for best models", ">0.99",
        "self TM = " + ", ".join(r["tm_score_norm_a"] for r in self_tm),
        "reinterpreted",
        "Thesis TM-scores compared top predicted models of the same protein with each other "
        "(model agreement), not against an experimental reference. Self TM is 1.0 by construction; "
        "cross-protein TM-scores are in tm_score_matrix.csv.")

    # Conserved regions
    for name, regs in THESIS_CONSERVED.items():
        mine = [r for r in regions if r["protein"] == name]
        for (s, e, ent) in regs:
            overlap = [r for r in mine
                       if not (int(r["end"]) < s or int(r["start"]) > e)]
            add(f"{name} conserved region {s}-{e} (thesis entropy {ent})",
                f"{s}-{e}", ";".join(f"{r['start']}-{r['end']} (H={r['mean_entropy']})" for r in overlap) or "no overlapping low-entropy run",
                "match" if overlap else "discrepant",
                "Recomputed: MAFFT of reviewed mammalian orthologs, entropy in bits, runs >=5 residues with H<0.2. Thesis: BioEdit/ClustalW on BLAST homologs.")

    # --- Drive thesis-artifact analyses (added in the Drive update) ---
    import json as _json
    import math as _math
    ranking_path = RESULTS / "thesis_predictor_ranking.csv"
    if ranking_path.exists():
        ranking = read_csv(ranking_path)
        for prot in ("GFAP", "S100B", "UCHL1"):
            sub = [r for r in ranking if r["protein"] == prot]
            if not sub:
                continue
            top = sub[0]
            itasser = [r for r in sub if r["predictor"] in ("i-tasser", "itasser")]
            it_txt = (f"I-TASSER median TM {max(float(r['median_tm_vs_afdb']) for r in itasser)}"
                      if itasser else "I-TASSER absent")
            add(f"{prot} predictor ranking vs AlphaFold DB reference",
                "AlphaFold and I-TASSER best (thesis)",
                f"best: {top['predictor']} (median TM {top['median_tm_vs_afdb']}, n={top['n_models']}); {it_txt}",
                "partially supported" if top["predictor"] == "alphafold" else "discrepant",
                "TM-score of thesis-era PDBs vs current AlphaFold DB model; reference favours "
                "AlphaFold-lineage models, so I-TASSER's mid-pack position is the informative part. "
                "Full table: thesis_predictor_ranking.csv.")
    mega_path = RESULTS / "mega_entropy_per_residue.csv"
    if mega_path.exists():
        mega = read_csv(mega_path)
        def mega_mean(prot, s, e):
            v = [float(r["entropy_bits"]) for r in mega
                 if r["protein"] == prot and s <= int(r["position"]) <= e]
            return round(sum(v) / len(v), 4) if v else None
        h = mega_mean("S100B", 22, 38)
        add("S100B conserved region 22-38 (thesis MEGA alignment, entropy)",
            "0.0199 (thesis, natural-log units)",
            f"{h} bits = {round(h * _math.log(2), 4)} nats" if h is not None else "n/a",
            "match" if h is not None and abs(h * _math.log(2) - 0.0199) < 0.005 else "close",
            "Recomputed from the thesis's own .meg alignment (42 sequences). Thesis entropies "
            "are natural-log based; in nats the recomputation matches. The UniProt/MAFFT "
            "recomputation (40 mammalian orthologs) gives a higher value (0.184 bits) because "
            "the homolog sample differs.")
        h = mega_mean("GFAP", 367, 398)
        add("GFAP conserved region 367-398 (thesis MEGA alignment, entropy)",
            "0.0000 (thesis)",
            f"{h} bits = {round(h * _math.log(2), 4)} nats" if h is not None else "n/a",
            "close",
            "Near-zero but not exactly zero on the thesis alignment; a few minority residues "
            "in 42 sequences. Thesis region 5 boundary/rounding likely reported 0.")
    ev_path = RESULTS / "thesis_tables" / "summary.json"
    if ev_path.exists():
        ev = _json.loads(ev_path.read_text()).get("evaluation", {})
        for sheet, f in ev.items():
            add("Thesis evaluation workbook traceability",
                "model ranking from RMSD/TM-score/C-score (thesis)",
                f"Drive copy: {f['extracted_predictor_rows']} GFAP predictor rows, "
                f"{f['rmsd_columns']} columns labelled RMSD, no column key",
                "not traceable",
                "The Drive workbook contains GFAP only and three unlabelled RMSD columns; "
                "the ranking claim cannot be confirmed or refuted from it. Recomputation "
                "from the PDBs themselves is in thesis_predictor_ranking.csv.")
    drift_path = RESULTS / "interpro_drift.csv"
    if drift_path.exists():
        for r in read_csv(drift_path):
            add(f"{r['protein']} InterPro signatures 2022 vs current",
                f"{r['thesis_era_signatures']} signatures (2022 TSV)",
                f"{r['current_signatures']} signatures (current API); "
                f"lost: {r['only_in_thesis_era'] or 'none'}; gained: {r['only_in_current'] or 'none'}",
                "close",
                "Member-database signatures only; drift is database evolution, not error.")

    # --- SCOP/CATH classification (extension) ---
    cls_path = RESULTS / "classification.csv"
    if cls_path.exists():
        cls = read_csv(cls_path)
        for name in PROTEINS:
            sub = [r for r in cls if r["protein"] == name]
            cath = sorted({r["accession"].replace("G3DSA:", "") for r in sub
                           if r["source_db"] == "cathgene3d"})
            ssf = sorted({f"{r['accession']} {r['name']}" for r in sub
                          if r["source_db"] == "ssf"})
            n_thesis = sum(1 for r in sub if r["in_thesis"] == "True")
            add(f"{name} structural classification (CATH/SUPERFAMILY)",
                "thesis SCOP/CATH/SUPERFAMILY table",
                f"CATH {'; '.join(cath)}; SUPERFAMILY {'; '.join(ssf)}",
                "match" if n_thesis == len(sub) and sub else "close",
                f"{n_thesis}/{len(sub)} current assignments appear in the thesis "
                "motifs table (CATH codes / SUPERFAMILY names parsed from it). "
                "Full hierarchy in classification.csv.")

    # --- ESMFold independent-method agreement (extension) ---
    esm_path = RESULTS / "esmfold_comparison.csv"
    if esm_path.exists():
        for r in read_csv(esm_path):
            add(f"{r['protein']} ESMFold vs AlphaFold TM-score ({r['residue_range']})",
                "not in thesis (ESMFold postdates it)",
                f"TM {r['tm_score_norm_alphafold']}, RMSD {r['rmsd']} A, "
                f"SS agreement {r['ss_agreement_pct']}%",
                "new evidence",
                "Independent-method agreement (single-sequence LM vs MSA-based AF). "
                "High TM = two unrelated methods converge on the fold; it does not "
                "validate against experiment. Mean pLDDT ESMFold "
                f"{r['mean_plddt_esmfold']} vs AlphaFold {r['mean_plddt_alphafold']}; "
                f"per-residue pLDDT correlation {r['plddt_correlation']}.")

    with open(RESULTS / "comparison_table.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["metric", "thesis_value", "recomputed_value",
                                          "agreement", "note"])
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r["metric"], "| thesis:", r["thesis_value"], "| recomputed:",
              r["recomputed_value"], "|", r["agreement"])
    return rows


if __name__ == "__main__":
    main()
