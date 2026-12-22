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

All four approved by the user on 2026-12-21 ("ok"), after the week-1 pilot and before any
full-run gene was scored. The pilot itself is unaffected.

**A1. Gene list (full run).** GTDB r232 representative-genome proteins (Prodigal calls,
`gtdb_proteins_aa_reps_r232.tar.gz`), bacteria only, searched with Pfam IIGP (PF05049),
MMR_HSR1 (PF01926) and NCBIfam Era (TIGR00436), Der (TIGR03594), EngB (TIGR03598).
A protein is a **bacterial IRG** if its IIGP full-sequence score is at least 60 bits, its
length is 300–450 residues, and its IIGP match starts within its first 120 residues (GTPase
domain first, room for the helical domain after it). The count is reported against the
conjecture's 317 and checked against the six pilot proteins; a mismatch is reported, not tuned away.
Coordinates come from the Prodigal headers, DNA from the NCBI assembly of the same accession.

**A2. Related GTPases (controls), replacing the unreleased 298.** From the genera that carry
an IRG: proteins with exactly one MMR_HSR1 domain (at least 20 bits) that starts within the
first 120 residues, at least 150 residues after that domain's end, length 300–450, IIGP score
below 60 or absent, and not Era, Der or EngB at the NCBIfam trusted cutoffs. Per genus, as many
controls as IRGs are drawn (seed 20261221), same genomes first. "Helical" is not verified
(no structure prediction): the 150-residue tail is a length proxy. Residue 106 of a control is
the residue aligned with Irga6 106 in one MAFFT (`--auto`) alignment of all IRGs, controls and
Irga6; a control with a gap there is dropped from P4.

**A3. Slim design (cost cap 32 GPU-h, estimate ~29).**
- Fast pass on every gene (IRGs, controls, housekeeping): P2, P3, P4 as defined above.
- IRG panel: the 10 key codons plus 10 random codons (seed 20261221), all changes → P1, P5, P6.
- Control panel: the codon aligned with Irga6 106, all changes (descriptive contrast for P5).
- Housekeeping panel: the full 40-codon panel on 30 genes (at most one per genus, seed
  20261221) → P1.
- P1 is computed over the IRGs (20-codon panel) and those 30 housekeeping genes.

**A4. P6 measure.** Codon certainty underrates Arg (two codon families), so P6 now uses
variant scores. Per IRG: d159 = mean of the 19 missense scores at residue 159; ref = median,
over the 10 random panel codons, of each codon's mean missense score. Per genus: median of
(d159 − ref). P6 holds for a genus if that median is below 0 (159 costs more than a typical
residue). Pass rule unchanged: true in at least 70% of genera.

**A5. Held-out genomes (sanity check).** An IRG genome is "new" if its accession (without the
RS_/GB_ prefix and version) is absent from the GTDB r220 bacterial taxonomy file. P4 is
repeated on new genomes alone (rule: same direction, at least half the effect).

**A6. Controls exclude YchF (approved by the user 2026-12-21, before the GTDB search ran).**
A mock run on the six pilot genomes showed that the A2 definition selects the universal
housekeeping GTPase YchF in 5 of 6 genomes, which would turn P4 into a test of familiar versus
unfamiliar genes. Controls are therefore drawn as in A2 but excluding proteins at or above the
NCBIfam YchF trusted cutoff (TIGR00092, 279.2 bits). Fallback, fixed now: if the YchF-excluded
set has fewer than 100 controls or covers fewer than 30 genera, use the A2 set (YchF included)
for P4. Both sets are scored and reported either way.

**A7. Technical exclusion and set sizes (2026-12-21, after gene selection, before any full-run
scoring).** Genes on contigs shorter than the 8,192-nt window are dropped (108 genes, mostly in
fragmented metagenome assemblies), so every gene is scored with the same context length. Sets
as scored: 226 IRGs in 105 genera (87 from genomes absent from r220; 255 before the drop;
conjecture: 317), 191 YchF-excluded controls in 88 genera (A6 rule met: use this set for P4),
225 A2 controls (scored and reported as the secondary set), 597 housekeeping genes, 30 of them
with the full panel. The V. parahaemolyticus pilot IRG is absent because strain CDC_K4557 is not
a GTDB representative; the other five pilot IRGs are in the set. Two controls with a gap at the
Irga6-106 column are dropped from P4.
