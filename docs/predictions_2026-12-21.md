# Predictions file: Evo 2 and the bacterial IRG conjecture

Written 2026-12-21, before any IRG gene was scored by Evo 2. Committed to git so the
timestamp is fixed. Plan: "Evo 2 plan: testing the bacterial IRG conjecture"
(https://claude.ai/artifact/UJ48yVBYtGUmyEiMimAn6X), pinned to Conjecture 279 as read on
2026-12-21 (https://conjectures.claude.com/conjectures/279; the page shows no version or date).

Thresholds below are the plan's starting values, now fixed. Any later change is an
amendment: dated, appended at the bottom, with the reason, and results under it are
labelled as amended.

## Definitions (fixed)

- **Model**: `evo2_7b` (1M-context checkpoint), bf16, env `bcr-evo2` (evo2 0.6.0) on Chimera.
- **Window**: 8,192 nt centred on the gene midpoint, shifted inward at contig ends;
  gene-sense orientation.
- **Window score**: mean log-likelihood per base (`score_sequences`, reduce `mean`) averaged
  over the window and its reverse complement. For insertions (Experiment 3), total
  log-likelihood (reduce `sum`) instead.
- **Variant score**: changed window score minus unchanged window score. More negative = less
  acceptable to the model.
- **Certainty** of a codon: probability of the true base (softmax over the full vocabulary, as
  `score_sequences` uses), averaged over codon positions 1 and 2, then averaged over the forward
  pass and the reverse-complement pass (the RC pass reads the same base with downstream context).
- **Percentile**: rank of a codon's certainty among all codons of the same gene, excluding the
  start and stop codons; 95 = more certain than 95% of that gene's codons.
- **Irga6 numbering**: mouse Irga6, UniProt Q9QZ85 (413 aa). Positions are mapped by a MAFFT
  L-INS-i alignment of bacterial IRGs with Irga6. P-loop = Irga6 76–83 (G76…K82 S83);
  switch I threonine = T102; residue 106 = catalytic Glu; G3 = D126–G129 (DLPG); residue 159 =
  dimer-interface Arg; insertion site = between 91 and 97.
- **Housekeeping GTPases**: Era, Der, EngB (RefSeq names "GTPase Era", "ribosome biogenesis
  GTPase Der", "ribosome biogenesis GTP-binding protein YihA/YsxC") in the same genome. Their
  P-loop is the first `GxxxxGK[ST]` match; for Der, the GD1 (N-terminal) lysine is primary and
  GD2 is reported separately. Never pick a housekeeping protein by INSDC name alone
  (GenBank calls the F. saccharophilum IRG "EngB").
- **Panel (full pass)**: per gene, key codons plus 30 random codons. Each panel codon gets all
  19 amino-acid changes (most common codon for each amino acid in that genome's CDS), one
  silent change (most common synonymous codon other than the current one; none for Met/Trp),
  and one stop (genome's most common stop codon). Random codons are drawn uniformly from
  codons 2 to L−1, excluding key codons, with seed 20261221.
- **Genus pooling**: per-gene values are averaged within genus first; tests and pass fractions
  count genera, not genes.

## Planned predictions, Experiment 1

| # | Prediction | Test | Pass rule |
|---|---|---|---|
| P1 (gate) | Stop < missense < silent | Per gene: mean stop score < mean missense score < mean silent score | True in ≥ 90% of genes (IRGs and housekeeping pooled) |
| P2 (gate) | P-loop lysine of Era, Der (GD1), EngB is found | Per genus: median percentile of those lysines ≥ 90 | True in ≥ 80% of genera |
| P3 | Bacterial IRGs keep GTP binding | Per genus: median percentile over IRG P-loop K82 and G3 D126 and G129 ≥ 90 | True in ≥ 80% of genera |
| P4 | Residue 106 is needed in IRGs, not in related GTPases | Genus-level rank-sum (one-sided), IRG percentile at 106 vs the aligned residue in the 298 related GTPases | p < 0.01 |
| P5 | The acidic charge matters at 106 | Per gene: mean of (Glu↔Asp swap score) > mean of (→Ala, →Gln scores) | Holds in the Glu type and in the Asp type (median over genera of each type) |
| P6 | Residue 159 is constrained | Per genus: median percentile at 159 > 50 | True in ≥ 70% of genera |

P1 and P2 are gates: if either fails, stop and fix the method before reading P3–P6.
P3 is weak by design (any GTPase should pass). P4 and P5 carry the weight. P4 needs the
related-GTPase set and the rebuilt gene list, so it is not read in the pilot.

Multiple testing: Holm correction across P4 and the planned tests of Experiment 2 and 3 when
those are written. Everything else is exploratory and labelled so.

## Pilot (week 1) scope

Six named IRGs (V. parahaemolyticus once its accession is found) and the housekeeping
GTPases of the same genomes. The pilot reads P1 and P2 (gates), and reports P3, P5 and P6
descriptively only (n is 4–5 genera; no pass/fail is claimed for them from the pilot).
Speed (nt/s) is measured to size the full run.

## Amendments

(none yet)
