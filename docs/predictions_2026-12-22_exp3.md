# Experiment 3 (insertion swap): design and decision rules — amendment A8

Written 2026-12-22, before any Experiment 3 sequence was scored. Approved by the user (run of
about 3.1 GPU-h, two jobs) before any scoring. Extends docs/predictions_2026-12-21.md (definitions, gene sets
A1–A7 and scoring model unchanged: evo2_7b, 8,192-nt windows, both strands).

## What is inserted where

- **The site (s91).** Animal IRGs carry five residues between Irga6 G91 and E97 (Irga6 92–96,
  IGNEE). 222 of 226 bacterial IRGs have a clean five-residue gap there in the L-INS-i alignment.
  Insertions go right after the residue aligned to Irga6 91 (glycine in 220/225 genes).
- **Named insertions (16).** The animal consensus LKDED (group-weighted over 5-residue
  insertions in mammals, zebrafish, other vertebrates, Xenopus, amphioxus, molluscs and
  cnidarians; data/exp3/euk_insertions.tsv); 11 real animal versions (mouse Irga6 IGNEE, Irgb6
  VGHEE, Irgm1 IGHDE; human IRGC LEAED; Xenopus VPDEE; zebrafish LGDED, LSQED; python LGDEE;
  amphioxus LKPKA; clam LMADD; coral LCDDD); 4 non-animal versions (Reticulomyxa LKPGD,
  Symbiodinium LKPRS, Prorocentrum LNDDD, Ceratodon LRAKD). Non-animal IRGs whose insertion is
  not five residues long (Chlamydomonas, Acanthamoeba, Seminavis) are left out.
- **Random insertions.** 20 random 5-mers per gene at s91, drawn from that gene's own loop
  composition (residues aligned to Irga6 coil positions in PDB 1TQ4 chain A, residues 15–413);
  seed 20261221 + gene name.
- **Other loops.** Rule: Irga6 coil segments of at least 3 residues, not overlapping the P-loop
  (76–83), s91 / switch I (91–111) or residue 159, with every residue aligned in at least 95%
  of bacterial IRGs. The rule gives exactly five loops, centred on Irga6 198, 265, 296, 353 and
  380. At each: the consensus LKDED + 5 random 5-mers.
- **Family control.** YchF-excluded controls (A6) with a residue aligned to Irga6 91 in the
  IRG+control alignment: consensus + 20 random 5-mers at s91. 126 of 191 controls qualify (62
  genera); the other 65 lack the whole helix segment around the site.
- **Animal deletions.** 10 animal IRGs with RefSeq genome coordinates (mouse Irga6, Irgb6,
  Irgm1; human IRGC; Xenopus; two zebrafish; salmon; amphioxus; sea anemone), genomic 8,192-nt
  windows in gene-sense orientation. Delete the five residues at s91, and as controls five
  residues centred on each other loop where the span is ungapped, inside one exon and inside the
  window. 46 deletions in all. No mollusc gene: none had usable RefSeq coordinates.
- **Codons.** Host genome's most common codon per amino acid.
- **Score.** Δ = change in the window's total log-likelihood (sum over positions), variant minus
  reference, averaged over the two strands. Every insertion adds 15 nt and every deletion removes
  15 nt, so comparisons are always between edits of the same length. The per-base-mean change is
  written too, for reference only.

Panel: 17,542 edits (14,850 bacterial IRG, 2,646 control, 46 animal), estimated 3.1 GPU-h.

## Decision rules

Per gene and site, z(X) = (Δ_X − mean Δ_random) / SD Δ_random (the gene's 20 random insertions at
s91, SD with n−1). Genus pooling as before: gene → genus median → median over genera.

**E3a (planned).** Per IRG: A = median z over the 11 animal insertions at s91.
- *Disfavored*: median over genera of A ≤ −2 **and** one-sided Wilcoxon signed-rank test that
  genus values are below 0 gives p < 0.01 after Holm correction across E3a and E3b.
- *Tolerated*: median over genera of A > −1.
- Otherwise: in between (reported as inconclusive).

**E3b (planned).** Per IRG: B = (mean Δ of the 20 random s91 insertions − mean Δ of the 25
random other-loop insertions) / SD of the 25 random other-loop insertions.
- *Site tightly constrained*: median over genera of B ≤ −2 and one-sided Wilcoxon p < 0.01
  (Holm).
- *Site as tolerant as other loops*: median over genera of B > −1.
- Otherwise: in between.

**E3c (exploratory).** Consensus z at s91 in controls versus IRGs, genus means, two-sided
Mann–Whitney. Also exploratory: consensus z and non-animal z in IRGs; consensus at s91 versus at
the other loops; E3a on genomes absent from r220.

**E3d (descriptive, 10 genes).** Animal IRGs *depend on the insertion* if the s91 deletion has a
lower Δ than every loop deletion in that gene, in at least 7 of the 10 genes. *Do not* if that
holds in 3 or fewer. Otherwise in between.

Reading (from the plan): tolerated (E3a) and not tightly constrained (E3b) → nothing suggests
selection would remove the insertion in bacteria; the conjecture's ancestry argument stands.
Disfavored or tightly constrained → loss after transfer from animals becomes plausible; the
ancestry argument weakens. Limit: every insertion is new to the model; the random insertions
measure that penalty, and the test says nothing about the ancestor or the direction of transfer.
