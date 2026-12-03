# Discrepancies between recomputation and thesis

Every place where the recomputed value disagrees with the thesis
(BioTechnologia 2025, DOI 10.5114/bta/202470), with the most likely
technical explanation. Disagreement is treated as a finding.

## 1. Buried-residue fractions (largest discrepancy)

| Protein | Thesis | Recomputed (rSASA<0.25) | At 0.30 |
|---|---|---|---|
| GFAP | 63.89% | 0.23% | 1.62% |
| S100B | 66.30% | 31.52% | 35.87% |
| UCHL-1 | 57.40% | 56.95% | 62.33% |

**Explanation.** The thesis values are PredictProtein solvent-accessibility
class predictions from sequence. PredictProtein's "buried" class is a
learned per-residue label, not a geometric rSASA threshold, and for
coiled-coil proteins it systematically over-calls burial: heptad-position
residues look "core-like" to the predictor. Geometrically, the GFAP
AlphaFold monomer is a thin rod (mean pLDDT 80.0) in which nearly every
residue is within one side-chain length of solvent, so almost nothing
falls below rSASA 0.25. In the assembled filament, rod–rod interfaces
would bury more surface, but no monomer-based number supports 63.89%.
S100B is a small (92 aa) all-helical protein whose dimer interface is
absent in the monomer model, which explains part (not all) of its gap.
UCHL-1, a globular enzyme, agrees closely — the methods converge exactly
where the protein has a conventional hydrophobic core.

**Consequence.** The thesis inference that GFAP's 63.89% burial confers
proteolytic resistance and explains its persistence in biofluids rests on
a number that does not reproduce geometrically. The persistence itself is
well documented clinically; the structural explanation needs testing
against measured CSF proteomics rather than the burial percentage.

## 2. Secondary structure

- GFAP helix 72.0% vs thesis 65.0% (+7.0 pp, discrepant); strand 2.3% vs
  6.2%; coil 25.7% vs 28.7%. The AlphaFold rod is more continuously
  helical than PredictProtein's sequence consensus, which inserts breaks
  at heptad irregularities. DSSP-lite also extends helices through
  marginally H-bonded turns.
- UCHL-1 strand 10.8% vs 17.9%, coil 49.8% vs 41.3%. Two effects: (a)
  DSSP-lite bridge detection implements only canonical ladder patterns,
  undercounting short/isolated bridges relative to full DSSP; (b)
  PredictProtein tends to over-predict strand in mixed alpha/beta
  proteins. Helix agrees (39.5% vs 40.8%).
- S100B agrees well (helix 64.1% vs 67.4%; coil 33.7% vs 32.6%); the 2.2%
  "strand" is two residues in a bridge-like H-bond pattern, an artifact
  of the simplified bridge rule on a 92-residue protein.

## 3. TM-scores > 0.99

The thesis reported TM-scores above 0.99 for its best models. Those
numbers came from TM-align comparisons among the top-ranked predicted
models of the same protein — agreement between predictors, which is
expected when several servers converge on the same fold — not from
comparison against an experimental reference (none exists for full-length
GFAP). Recomputed self TM-scores are 1.0 by construction, and
cross-protein TM-scores (GFAP–S100B 0.09/0.31, GFAP–UCHL-1 0.11/0.18,
S100B–UCHL-1 0.34/0.20, normalizations by first/second chain) confirm
three unrelated folds. The thesis model ranking (AlphaFold/I-TASSER best)
cannot be confirmed or refuted from its stored evaluation workbook; this
reanalysis does not reproduce that ranking either, having one model per
protein.

## 4. Conserved regions

- **S100B 22–38**: thesis entropy 0.0199 (essentially invariant). Across
  40 mammalian orthologs the mean entropy over 22–38 is 0.184 bits, with
  several positions at 0.286 bits (a single minority residue in ~40
  sequences). The region is conserved but not invariant; the thesis value
  likely reflects a smaller, more closely related homolog set from BLAST.
  Our run-detection (≥5 residues with H<0.2) finds no run there because
  0.286-bit positions interrupt it.
- **GFAP 367–398**: thesis entropy 0.0000. We find an overlapping
  low-entropy run at 352–371 (mean H = 0.008 bits) and mean H = 0.368
  bits over 367–398 as a whole. The C-terminal rod segment is highly
  conserved; exact boundaries depend on the homolog sample and the
  run-definition.
- Entropy bases may also differ: ours is log2 (bits); the thesis does not
  state its base (BioEdit reports Shannon entropy; near-zero values are
  base-insensitive, so this does not explain the S100B gap).

## 5. STRING GFAP–S100B score

Thesis (STRING v11.5): 0.925. Current STRING: 0.897, with text-mining
0.866, co-expression 0.235, experiments 0.077. STRING recomputes scores
each release as evidence accrues; a 0.028 drift over several releases is
expected and does not change the qualitative conclusion (strong
association, driven mainly by co-mention/co-expression rather than direct
experimental interaction evidence).

## 6. Motif counts

Thesis: GFAP 4, S100B 8, UCHL-1 1 (combined PROSITE/MEME/server hits,
curated). PROSITE pattern scan alone: GFAP 30, S100B 4, UCHL-1 11 raw
pattern matches, dominated by generic phosphorylation-site patterns
(PKC/CK2/cAMP sites). The counts measure different things; the thesis
numbers are curated functional motifs, ours are unfiltered pattern hits.
PTM site counts (thesis 2/3/1) are analysed in §12.

## 7. Items that reproduced exactly

- All four thesis domains recovered via InterPro: PF00038 (GFAP 68–376),
  PF04732 (GFAP 6–67), cd05027 (S100B 2–89), cd09616 (UCHL-1 5–219).
- UCHL-1 catalytic triad Cys90/His161/Asp176 confirmed residue-by-residue
  on NP_004172.2.
- UCHL-1 buried fraction 56.95% vs thesis 57.40%.
- S100B coil fraction 33.7% vs 32.61%; UCHL-1 helix 39.46% vs 40.81%.

## 8. Thesis model ranking, recomputed from the thesis's own PDBs

The Drive subset yielded 344 unique GFAP models, 92 S100B models and 11
UCHL-1 models after exact-duplicate removal (887 PDBs on Drive in total).
Each was scored by TM-score against the current AlphaFold DB model
(`results/thesis_predictor_ranking.csv`):

- **S100B**: AlphaFold-era models rank first (median TM 0.982), then
  Orion (0.933), GalaxyWEB (0.927), SWISS-MODEL (0.908), Robetta (0.907);
  I-TASSER is sixth (0.871). Phyre2 (0.755), Quark (0.694) and LOMETS
  (0.433) trail.
- **UCHL-1**: AlphaFold 0.9999 (the stored model is essentially the
  current AFDB model), Orion 0.975, Phyre2 0.966, SWISS-MODEL 0.961,
  Robetta 0.957, GalaxyWEB 0.871. No I-TASSER model survives on Drive.
- **GFAP**: AlphaFold-era models rank first but at median TM only 0.565;
  every other predictor sits at 0.19–0.33. The GFAP rod's conformation
  differs substantially between the 2021–22 AlphaFold2-era models and the
  current AFDB v6 model, so absolute TM values are low for all predictors
  and the ranking is less decisive than for the two globular proteins.

**Verdict on the thesis claim** ("AlphaFold and I-TASSER were the best
servers"): the AlphaFold half is supported under a modern reference; the
I-TASSER half is not — I-TASSER models are mid-pack for S100B and GFAP
and absent for UCHL-1. Two caveats: the AFDB reference inherently favours
AlphaFold-lineage models, and the thesis ranking also weighed C-score,
QMEAN and stereochemistry, not TM alone. The thesis's own transcribed
TM-scores (Evaluation workbook, 3Drefine block: AlphaFold 0.2399 vs
Phyre2 0.5949) actually contradict its conclusion for GFAP — those
transcribed values were TM-align scores between refined model pairs, a
different quantity from accuracy against a reference, which is how a
self-contradictory table could sit under a confident conclusion.

**Evaluation workbook traceability.** The Drive copy of
`Evaluation (version 1).xlsb.xlsx` contains one sheet with 100 GFAP
predictor rows (the fuller local version reportedly has ~970 rows across
proteins). Its metric band has three columns labelled "RMSD" and two
labelled "GDT-HA" with no key stating which comparison each represents,
and rows such as ORION carry text ("Multiple Chain") inside numeric
columns. The ranking claim cannot be confirmed or refuted from this
workbook; recomputation from the PDBs (above) is the traceable route.

## 9. Conservation: the entropy-base resolution

Recomputing entropy from the thesis's own MEGA alignments (42 sequences
per protein, `results/mega_entropy_per_residue.csv`) reproduces the
thesis numbers once the logarithm base is recognised: S100B 22–38 gives
0.0286 bits = **0.0198 nats**, against the thesis's 0.0199 — the thesis
entropies are natural-log based. GFAP 367–398 gives 0.0477 nats against
the thesis's 0.0000 (near-zero, not exact; a few minority residues in 42
sequences). UCHL-1 regions 125–144 and 196–223 recompute to exactly 0.
The higher entropies from this reanalysis's UniProt/MAFFT alignment
(S100B 22–38: 0.184 bits) reflect a different, broader mammalian sample,
not an error in either computation. Pairwise p-distances to human in the
thesis alignments are small (max 0.084 GFAP, 0.044 S100B, 0.045 UCHL-1),
consistent with the strong conservation reported.

## 10. Drive coverage vs the thesis record

The Drive copy (7,788 files) is GFAP-heavy and partial relative to the
thesis's local tree (~16,959 files):

- PDBs: GFAP 780, S100B 93, **UCHL-1 only 14** (10 unique after
  deduplication; no I-TASSER or refined UCHL-1 models survive).
- The Evaluation workbook on Drive covers GFAP only (100 rows).
- `Conserved Region.xlsx` lists GFAP and UCHL-1 regions but no S100B rows.
- **No STRING output exists anywhere in the 7,788 files** (verified by
  inventory search: zero paths matching "string", "enrichment" or
  "cytoscape"; the four "network" hits are SMART web-page assets). The
  thesis Methods §3.4 STRING analysis and the 0.925 GFAP–S100B score
  therefore have no surviving artifact; our fresh STRING query (0.897)
  is the only checkable version.
- InterPro drift 2022→current is minimal: identical member-signature
  sets for S100B; GFAP lost PTHR45652:SF9; UCHL-1 lost PTHR10589:SF19 and
  gained PS52048 — database evolution, not thesis error.
- Thesis-era secondary structure: 46 GFAP I-TASSER .ss files give a
  median helix content of 78.4%, closer to our coordinate-derived 72.0%
  than to the thesis's PredictProtein 65.0% — the thesis's own model-era
  assignments already disagreed with its headline percentages.

## 11. Note on accessions

S100B's UniProt accession is **P04271**. An earlier data package for this
work listed P31949, which is S100-A11, a different protein (105 aa); the
error was caught because the P31949 AlphaFold model has 105 residues
against the 92-aa RefSeq sequence. All results here use P04271.

## 12. PTM sites: curated evidence vs pattern predictions

The thesis PTM counts (GFAP 2, S100B 3, UCHL-1 1) came from prediction
servers. Recomputation splits the question into two evidence classes
(`results/ptm_sites.csv`, `results/ptm_summary.csv`):

- **UniProt-curated sites**: GFAP 15 (8 with experimental evidence,
  ECO:0000269 — including AURKB/ROCK1 phosphorylation at Thr7/Ser13/
  Ser38 and citrullination at Arg30/36/270/406/416), S100B 2 (1
  experimental), UCHL-1 5 (4 experimental, including S-farnesyl Cys220).
- **Pattern predictions**: 29 / 3 / 11 PROSITE-PTM + sequon hits —
  unfiltered, dominated by generic kinase patterns, and not comparable
  to curated counts.
- **Thesis MotifScan rows** (12 PTM-pattern claims parsed from the
  thesis motifs table): 2 supported by a curated site of the same class
  within ±3 residues (GFAP cAMP/cGMP-kinase 4–7 and CK2 16–19, both
  landing on the experimentally evidenced N-terminal phosphorylation
  cluster), 10 pattern-only, 0 not-reproduced. The thesis's amidation,
  N-glycosylation and N-myristoylation pattern claims for GFAP have no
  curated support; GFAP is cytosolic, so an N-glycosylation sequon hit
  is a pattern artifact, not a plausible modification.

## 13. Structural classification (CATH / SCOP)

Current InterPro assignments reproduce the thesis table exactly:
GFAP CATH 1.20.5.1160 / 1.20.5.170 / 1.20.5.500 (Mainly Alpha, Up-down
Bundle) and SUPERFAMILY SSF64593 (intermediate filament coiled coil);
S100B CATH 1.10.238.10 (EF-hand) and SSF47473; UCHL-1 CATH 3.40.532.10
(Peptidase C12) and SSF54001 (Cysteine proteinases). The thesis table
additionally lists a GFAP 1.10.287.1490 (Helix Hairpins) CATH hit from
a structural relative (4iloA00) that current Gene3D does not assign to
GFAP itself — a relative's classification, not GFAP's.

## 14. ESMFold vs AlphaFold: independent-method agreement

ESMFold (single-sequence LM) vs AlphaFold DB v6: S100B TM 0.955
(RMSD 0.85 Å), UCHL-1 TM 0.974 (1.00 Å) — two unrelated methods
converge on the same folds, the honest modern form of the thesis's
model-agreement claim. The GFAP rod (68–376; full length exceeds the
ESM Atlas 400-aa limit) diverges: TM 0.481, RMSD 4.59 Å, despite 98%
secondary-structure agreement and pLDDT correlation 0.85 — the two
models place the coiled-coil rod with different curvature/register.
For a repetitive helical rod this is the expected failure mode of
global TM on long helices, and it flags GFAP's rod geometry — not its
fold class — as the genuinely uncertain part of both models.
