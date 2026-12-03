# TBI Biomarker Structural Reanalysis

[![CI](https://github.com/ECHOPI207/tbi-biomarker-structural-reanalysis/actions/workflows/ci.yml/badge.svg)](https://github.com/ECHOPI207/tbi-biomarker-structural-reanalysis/actions/workflows/ci.yml)

A reproducible, code-first reanalysis of the structural bioinformatics in:

> Mohamed MM, El-Absawy EA, Ahmed HM, Hasan ME. Integration of proteomics and
> bioinformatics in traumatic brain injury biomarker discovery.
> *BioTechnologia* 2025;106(2):123–150. DOI: [10.5114/bta/202470](https://doi.org/10.5114/bta/202470)

The thesis characterised three traumatic-brain-injury biomarkers — **GFAP**,
**S100B** and **UCHL-1** — using roughly forty web servers, with results
transcribed by hand from server output. This repository recomputes the same
quantities from primary data with versioned code, so every number can be
regenerated and checked: sequences are fetched from NCBI, structures from
the AlphaFold Database, and each analysis is a small documented module.

## Headline results (recomputed vs thesis)

| Quantity | Thesis | Recomputed | Verdict |
|---|---|---|---|
| GFAP helix / strand / coil % | 65.0 / 6.2 / 28.7 | 72.0 / 2.3 / 25.7 | helix discrepant (+7.0 pp), strand & coil close |
| S100B helix / strand / coil % | 67.4 / 0 / 32.6 | 64.1 / 2.2 / 33.7 | close / close / match |
| UCHL-1 helix / strand / coil % | 40.8 / 17.9 / 41.3 | 39.5 / 10.8 / 49.8 | helix match; strand/coil discrepant |
| GFAP buried % | 63.89 | 0.23 (rSASA<0.25) | discrepant — see below |
| S100B buried % | 66.30 | 31.52 | discrepant |
| UCHL-1 buried % | 57.40 | 56.95 | match |
| Thesis domains (PF00038, PF04732, cd05027, cd09616) | reported | all recovered via InterPro | match |
| UCHL-1 catalytic triad Cys90/His161/Asp176 | reported | confirmed on NP_004172.2 | match |
| STRING GFAP–S100B combined score | 0.925 (v11.5) | 0.897 (current) | close (database drift) |
| TM-scores > 0.99 | claimed | reinterpreted: model-vs-model agreement, not accuracy vs experiment | — |
| GFAP conserved region 367–398 | entropy 0.0000 | overlapping low-entropy run 352–371 (H=0.008 bits) | match (partial overlap) |
| S100B conserved region 22–38 | entropy 0.0199 | mean H = 0.184 bits over 22–38, no ≥5-residue run under 0.2 | discrepant |
| PTM sites (GFAP / S100B / UCHL-1) | 2 / 3 / 1 predicted | 15 / 2 / 5 UniProt-curated (8 / 1 / 4 experimental) + 29 / 3 / 11 pattern hits | evidence classes differ — see below |
| CATH classification | thesis table | GFAP 1.20.5.1160/.170/.500; S100B 1.10.238.10; UCHL-1 3.40.532.10 | match (all in thesis table) |
| ESMFold vs AlphaFold TM | not in thesis | S100B 0.955 · UCHL-1 0.974 · GFAP rod 0.481 | new evidence |

The full row-by-row audit is in `results/comparison_table.csv`, and every
disagreement is analysed in `docs/discrepancies.md`. The single most
important finding: **the thesis's buried-residue fractions do not reproduce
from structure geometry.** UCHL-1 agrees (57.4% vs 56.9%), but GFAP — a thin
coiled-coil rod in the monomeric AlphaFold model — has essentially no
residue below rSASA 0.25 (0.23%), and S100B reaches only 31.5% against the
thesis's 66.3%. The thesis numbers came from PredictProtein's
sequence-predicted accessibility classes, a different quantity from
coordinate-based SASA; the inference drawn from them (burial explaining
GFAP's persistence in biofluids) therefore needs the proteomics test, not
the burial percentage, to stand.

## Thesis-artifact reanalysis (Drive subset)

The thesis's own files were recovered from Google Drive (7,788-file
inventory; 593 files downloaded under a documented selection) and
recomputed directly:

- **Model ranking**: 344 unique GFAP, 92 S100B and 11 UCHL-1 thesis PDBs
  scored against the current AlphaFold DB models. AlphaFold-era models
  rank first for all three proteins (median TM 0.982 S100B, 0.9999
  UCHL-1, 0.565 GFAP); I-TASSER is mid-pack (S100B 0.871, GFAP 0.245–0.316)
  and absent for UCHL-1. The thesis claim "AlphaFold and I-TASSER best"
  is therefore half-supported. Its own transcribed TM-scores (AlphaFold
  0.2399 vs Phyre2 0.5949 in the 3Drefine block) contradict the claim —
  they were model-pair agreement scores, not accuracy.
- **Evaluation workbook**: the Drive copy holds 100 GFAP rows, three
  columns labelled RMSD and no column key — the ranking is not traceable
  from it; the PDB recomputation above replaces it.
- **Conservation**: the thesis's MEGA alignments (42 sequences each)
  reproduce its entropies once the natural-log base is recognised
  (S100B 22–38: 0.0198 nats recomputed vs 0.0199 reported).
- **Coverage limits**: the Drive copy is partial — UCHL-1 has only 14
  PDBs, the workbook covers GFAP only, and no STRING output survives
  anywhere in the 7,788 files (verified by inventory search).

## Method in brief

- **Sequences**: NCBI E-utilities, RefSeq NP_002046.1 (GFAP, 432 aa),
  NP_006263.1 (S100B, 92 aa), NP_004172.2 (UCHL-1, 223 aa), with provenance.
- **Structures**: AlphaFold DB v6 models for P14136 / P04271 / P09936
  (mean pLDDT 80.0 / 91.4 / 93.6).
- **Secondary structure**: DSSP-lite — Kabsch–Sander H-bond energies on the
  model coordinates (documented simplification of DSSP).
- **Solvent accessibility**: Shrake–Rupley SASA; relative SASA against
  Tien et al. maxima; buried = rSASA < 0.25 (0.20/0.30 sensitivity reported).
- **Stereochemistry**: phi/psi with documented rectangular Ramachandran
  regions — 93.0% / 96.7% / 91.0% favoured (GFAP / S100B / UCHL-1).
- **Fold similarity**: TM-align (tmtools) pairwise matrix; cross-protein
  TM-scores 0.09–0.34 confirm three unrelated folds.
- **Conservation**: 40 mammalian orthologs per protein (UniProt), MAFFT
  alignment, per-residue Shannon entropy in bits.
- **Domains & motifs**: InterPro REST (Pfam/CDD/PROSITE/…) and a local
  PROSITE pattern scan (1,311 patterns; 30/4/11 hits).
- **Network**: STRING API (H. sapiens) — 3 edges, 109 enrichment rows.
- **PTM sites**: UniProt feature tables (MOD_RES/LIPID/CARBOHYD/DISULFID/
  CROSSLNK with ECO evidence codes) plus PROSITE PTM-pattern and
  N-glycosylation-sequon scans. Curated and predicted sites are reported
  as separate evidence classes in `results/ptm_sites.csv`; of the thesis's
  12 MotifScan PTM-pattern rows, 2 are supported by curated evidence at
  the same locus and 10 remain pattern-only.
- **Structural classification**: CATH-Gene3D and SUPERFAMILY (SCOP)
  assignments via InterPro, with full CATH hierarchy. Every current
  assignment appears in the thesis's own classification table.
- **ESMFold**: ESM Atlas fold API models compared with AlphaFold by
  TM-score/RMSD, pLDDT correlation and secondary-structure agreement.
  GFAP full length (432 aa) exceeds the API's 400-aa limit (HTTP 413);
  the rod domain (68–376) was folded instead.

## Try the pipeline on your own protein

**Protein Structure Pipeline Explorer** — **[try it live](https://protein-pipeline-explorer.streamlit.app/)** — is a Streamlit web app (`app/`)
that runs this repository's workflow on any protein: enter a UniProt
accession, paste a sequence, or pick GFAP / S100B / UCHL-1 as worked
examples. It validates the sequence, fetches InterPro domains and
CATH/SCOP classification, scans PTM patterns alongside UniProt-curated
sites, loads an AlphaFold DB model (or folds a pasted sequence with
ESMFold), computes secondary structure, SASA burial and Ramachandran
statistics from the coordinates, lists STRING partners, and offers
CSV/PNG/PDF downloads.

```bash
pip install -r app/requirements.txt
streamlit run app/streamlit_app.py
```

## Workflow

![Workflow](results/figures/workflow.png)

## How to run

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt   # plus MAFFT on PATH (apt install mafft)
python run_all.py                 # fetches data, computes, writes results/
pytest tests/ -q
```

Network access is required (NCBI, AlphaFold DB, UniProt, InterPro, STRING,
Expasy). Every fetch records its URL and date in `data/*_provenance.json`.

## Repository layout

```
src/        pipeline modules (one analysis per file, each runnable alone)
run_all.py  end-to-end driver
data/       fetched sequences, models, alignments, provenance (regenerable)
results/    CSVs + figures/ (comparison_table.csv is the audit core)
tests/      pytest suite
docs/       discrepancies.md — where recomputation and thesis disagree, and why
```

## Limitations

See `LIMITATIONS.md`. In short: AlphaFold models are predictions, not
experimental structures; DSSP-lite simplifies bridge detection; burial
thresholds are conventions; ortholog sets differ from the thesis's BLAST
homologs; PTM pattern hits are predictions, not measurements; and STRING/InterPro
are living databases whose answers drift between releases.

## Citation

If you use this reanalysis, cite the original paper (see `CITATION.cff`):
DOI 10.5114/bta/202470.
