# Limitations

1. **Predicted structures, not experimental ones.** All coordinate-based
   quantities (secondary structure, SASA, Ramachandran, TM-scores) are
   computed on AlphaFold DB v6 models. There is no experimental full-length
   GFAP structure, and the S100B/UCHL-1 models are monomers (S100B is a
   homodimer in vivo; GFAP assembles into intermediate filaments). Burial
   fractions in particular are assembly-state dependent.
2. **DSSP-lite is a simplification.** Hydrogen bonds use the Kabsch–Sander
   energy with geometrically reconstructed amide hydrogens; helix rules
   follow DSSP, but bridge detection implements only the two canonical
   ladder patterns and there are no bend/turn classes. Strand percentages
   are therefore lower bounds relative to full DSSP.
3. **Method mismatch with the thesis is inherent.** The thesis secondary
   structure and accessibility values are sequence-based predictions
   (PredictProtein consensus); this reanalysis measures the AlphaFold
   geometry. Disagreement quantifies method difference as much as error.
4. **Burial threshold is a convention.** rSASA < 0.25 with Tien et al.
   maxima is one defensible choice; 0.20/0.30 sensitivities are reported.
   PredictProtein's buried/exposed classes are not equivalent to any of
   these thresholds.
5. **Ramachandran regions are rectangular approximations**, not MolProbity
   contours; favoured percentages are indicative, and glycine handling is
   simplified.
6. **Ortholog sampling differs from the thesis.** Conservation uses up to
   40 mammalian UniProt sequences per protein (reviewed preferred, ±20%
   length filter) aligned with MAFFT. The thesis used BLAST-retrieved
   homologs aligned in BioEdit/ClustalW with unspecified sampling; entropy
   values are in bits here, while the thesis's entropy base is unstated.
7. **Living databases drift.** InterPro, STRING and PROSITE results are
   snapshots of the releases current at run time (URLs and dates in
   `data/*_provenance.json`); the thesis used STRING v11.5-era data.
8. **PTM evidence classes are not interchangeable.** Curated UniProt
   sites carry literature evidence (ECO codes reported per site);
   PROSITE/sequon pattern hits are unfiltered predictions with high
   false-positive rates and are reported separately. Neither reproduces
   the thesis's NetPhos-class predictor counts, and UniProt curation is
   itself incomplete (absence of a curated site is not evidence of
   absence). Alternate N-terminal processing annotations can duplicate
   a position (UCHL-1 Met1).
9. **TM-scores here do not validate the thesis model ranking.** The thesis
   ranked nine predictors × four refiners from hand-transcribed server
   metrics; this reanalysis has one model per protein. It establishes what
   TM > 0.99 meant (model agreement) and the cross-fold distances, not
   which 2021–22 server was best.
10. **No experimental validation.** Nothing here measures protein behaviour
    in biofluids; the burial–persistence inference can only be settled by
    proteomics data (e.g. PRIDE PXD035289), which is a separate project.
11. **Drive coverage is partial.** The thesis-artifact analyses use the
    Google Drive copy (7,788 files), which is GFAP-heavy: UCHL-1 has only
    14 PDBs (11 unique scored), the Evaluation workbook covers GFAP only,
    and no STRING output survives. Predictor labels are parsed from folder
    paths and may mislabel a minority of files; consensus TM-scores use a
    16-model sample per protein because all-pairs TM-align is too slow.
    The AlphaFold DB reference favours AlphaFold-lineage models in the
    ranking test.

12. **ESMFold comparison limits.** ESMFold is a single-sequence model;
    agreement with AlphaFold measures method convergence, not accuracy
    against experiment. GFAP could only be folded as the rod domain
    (68–376) because the ESM Atlas API rejects sequences over 400 aa;
    the rod's low TM (0.481) reflects coiled-coil geometry/register
    divergence between the two models despite 98% secondary-structure
    agreement, and TM-scores on long repetitive helices are sensitive
    to small curvature differences.
13. **Classification is database assignment, not structure determination.**
    CATH-Gene3D and SUPERFAMILY assignments are HMM/profile matches
    against known domains; they classify the fold family, they do not
    validate the AlphaFold model's local geometry.
