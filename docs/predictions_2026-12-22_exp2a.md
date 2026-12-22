# Experiment 2a (defense-neighborhood annotation) and the close-relatives check — amendment A9

Written 2026-12-22, before any Experiment 2a tool was run and before any clustering. The user
approved starting both ("yes", 2026-12-22). No GPU is used. Extends docs/predictions_2026-12-21.md
(gene sets A1–A7) and docs/predictions_2026-12-22_exp3.md (A8). The plan gives 2a's steps but no
test or pass rule; this file fixes them.

## A9a. Experiment 2a: are bacterial IRGs in defense or mobile neighborhoods?

**Genomes and gene calls.** Every genome holding a scored IRG (A7). Genes are called on the
whole NCBI assembly with pyrodigal (single mode, translation table 11), the same algorithm GTDB
used. The focal IRG is the called gene on the same contig and strand with the same stop
coordinate as the GTDB protein.

**Loci per genome.**
- Each scored IRG.
- One housekeeping GTPase: Era if the genome has one in the A1 housekeeping set, else Der, else
  EngB.
- Three random genes, seed 20261221 + assembly accession, drawn from called genes at least 20 kb
  from any IRG and from the housekeeping locus, on contigs at least as long as the shorter of the
  IRG's contig and 40 kb.
- Exploratory: each scored YchF-excluded control (A6) in these genomes.

**Window and neighborhood.** Focal gene ± 20 kb, cut at contig ends. Neighborhood = the 10 called
genes on each side of the focal gene (fewer at contig ends), focal gene excluded.

**Tools (run on every window the same way).** DefenseFinder (current models at run time,
versions recorded), PADLOC (database version recorded), geNomad end-to-end (default settings,
database version recorded).

**Marks.**
- *Defense*: a neighborhood gene that is part of any DefenseFinder system, or of any PADLOC
  system other than `DMS_other`. (`DMS_other`, lone defense-associated genes, is reported
  separately as exploratory.)
- *Mobile*: a neighborhood gene inside a geNomad provirus region, or any neighborhood gene of a
  window that geNomad classifies as plasmid or virus.

**Per-locus measure.** Fraction of neighborhood genes marked (defense; mobile), so cut windows
are not penalised. Per genus: mean over that genus's loci of each kind.

**Planned tests.**
- *2a-D*: IRG vs random loci, defense fraction. Paired one-sided Wilcoxon signed-rank across
  genera that have both (IRG greater).
- *2a-M*: the same for the mobile fraction.
- Holm correction across all planned tests so far: P4, E3a, E3b, 2a-D, 2a-M.
- *Positive* if Holm-adjusted p < 0.01 and the median over genera of (IRG − random) > 0.
  *Negative* otherwise.

**Descriptive and exploratory.** IRG vs housekeeping (same test, no pass rule); fraction of IRG
and random loci with at least one defense gene; Glu-type vs Asp-type IRGs (the plan's "positive
in the Glu type only" outcome); related-GTPase control loci; `DMS_other` included; the defense
systems found next to IRGs, by type.

**Checks.** Positive control: known defense systems must be found somewhere in these genomes'
random and IRG windows (DefenseFinder finds at least one system in at least 30% of genera across
all windows). Leak check is not needed in 2a (no training).

## A9b. Close relatives (sanity check from the plan)

Cluster proteins with MMseqs2 `easy-cluster --min-seq-id 0.6 -c 0.8 --cov-mode 0`, separately
for each role (IRGs; YchF-excluded controls; A2 controls; housekeeping), and keep each cluster's
representative. Recompute P1–P6, held-out P4, E3a and E3b on the representatives only.
Rule (plan): all planned results hold, meaning every planned verdict stays the same.
