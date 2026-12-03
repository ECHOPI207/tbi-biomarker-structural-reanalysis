# Extension notes — PTM, SCOP/CATH classification, ESMFold (for the case-study report)

All numbers below are from executed code in `src/ptm.py`,
`src/classification.py`, `src/esmfold.py`; full tables in
`results/ptm_sites.csv`, `results/ptm_summary.csv`,
`results/classification.csv`, `results/esmfold_comparison.csv`.
Comparison table now has 44 rows (was 38). Tests: 26 passing.

## PTM headline numbers

| Protein | Thesis count (predicted) | UniProt-curated | of which experimental (ECO:0000269) | Pattern hits (PROSITE PTM + sequons) |
|---|---|---|---|---|
| GFAP | 2 | 15 | 8 | 29 |
| S100B | 3 | 2 | 1 | 3 |
| UCHL-1 | 1 | 5 | 4 | 11 |

- GFAP experimentally evidenced: phosphorylation Thr7, Ser13, Ser38
  (AURKB/ROCK1; PubMed 12686604, 9099667); citrullination Arg30, Arg36,
  Arg270, Arg406, Arg416 (PubMed 23828821). Similarity-evidence
  (ECO:0000250) sites make up the rest.
- UCHL-1: S-farnesyl Cys220 (experimental, PubMed 19261853),
  N-acetylmethionine (experimental), phosphoserine 125 (similarity).
- S100B: only N-terminal processing annotations are curated; no curated
  phosphorylation site despite thesis pattern claims.
- Thesis MotifScan PTM-pattern rows (12 parsed from the thesis motifs
  table): **2 supported** by curated evidence at the same locus (GFAP
  cAMP/cGMP-kinase 4–7, CK2 16–19 — both on the experimental
  N-terminal phospho-cluster), **10 pattern-only**, **0 not-reproduced**.
- Framing for the report: pattern hits are predictions, not
  measurements; GFAP's N-glycosylation sequon hit is a pattern
  artifact (cytosolic protein). Curated ≠ complete.

## Classification headline numbers

Every current assignment appears in the thesis's own table (match):

- **GFAP**: CATH 1.20.5.1160 (Vasodilator-stimulated phosphoprotein,
  105–217), 1.20.5.170 (298–377), 1.20.5.500 Single helix bin
  (229–297) — Class 1 Mainly Alpha, Architecture 1.20 Up-down Bundle,
  Topology 1.20.5 coiled-coil helices. SUPERFAMILY SSF64593
  Intermediate filament protein, coiled coil region (68–104, 294–372).
- **S100B**: CATH 1.10.238.10 EF-hand (1–92) — 1 Mainly Alpha, 1.10
  Orthogonal Bundle, 1.10.238 Helix Hairpins. SUPERFAMILY SSF47473
  EF-hand (1–89).
- **UCHL-1**: CATH 3.40.532.10 Peptidase C12 (1–223) — 3 Alpha Beta,
  3.40 3-Layer Sandwich, 3.40.532 Thiolase-related. SUPERFAMILY
  SSF54001 Cysteine proteinases (3–221).
- Thesis table also lists GFAP 1.10.287.1490 via a structural relative
  (4iloA00); current Gene3D does not assign it to GFAP itself.

## ESMFold headline numbers

| Protein | Range | TM vs AlphaFold | RMSD (Å) | Mean pLDDT ESMFold / AF | pLDDT corr. | SS agreement |
|---|---|---|---|---|---|---|
| S100B | full (92) | 0.9548 | 0.852 | 85.02 / 91.41 | 0.481 | 98.91% |
| UCHL-1 | full (223) | 0.9742 | 1.002 | 89.41 / 93.60 | 0.883 | 96.86% |
| GFAP | rod 68–376 (309) | 0.4807 | 4.589 | 78.22 / 91.45 | 0.854 | 98.06% |

- GFAP full length (432 aa) rejected by ESM Atlas API: HTTP 413
  "Sequence is longer than 400" — recorded in
  `data/esmfold_provenance.json`.
- Interpretation: S100B/UCHL-1 folds are method-independent (TM > 0.95
  from an unrelated single-sequence model). GFAP rod geometry is the
  uncertain part: same secondary structure, different coiled-coil
  curvature/register (TM 0.481). Figure: `results/figures/esmfold_tm.png`.
- ESMFold pLDDT stored 0–1 in its PDBs; rescaled to 0–100 in code.

## Workflow diagram

Updated: `results/figures/workflow.png` (PTM + SCOP/CATH in SEQUENCE &
FUNCTION; ESMFold in MODEL COMPARISON; 44 claims; 26 tests).
