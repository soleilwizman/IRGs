# Is the IRG's spot in the genome a defense hotspot? (amendment A20)

Written 2026-12-23, before any genome for this test was downloaded. The user approved the test ("yes") after
A19 R1 showed that GTDB has too few new IRG species for a powered replication. CPU only.

## Idea

Defense genes often sit in fixed "hotspots": spots between the same two conserved genes, where different
strains of a species carry different defense systems. If IRGs are defense genes, then in strains of the same
species that lack the IRG, the spot where the IRG sits in other strains should hold other defense genes more
often than comparable spots do.

This tests a different thing from Stage 1. Stage 1 asked whether genes next to the IRG are defense genes. Here
the IRG is absent from every genome that is scored.

## Genomes

- *Species:* GTDB r232 species that hold a known IRG genome (Stage 1, held-out or A19 R1), with at least 10
  genomes passing the quality filter. The feasibility count (no outcome data) gives 14 species and 8,546
  genomes:
  - *Acinetobacter*: *baumannii* 6,504, *pittii* 608, *oleivorans* 40;
  - *Aeromonas*: *veronii* 540, *hydrophila* 340, *dhakensis* 241, *rivipollensis* 51;
  - *Acidaminococcus*: *intestini* 76, *fermentans* 18, sp000437815 13;
  - *Comamonas acidovorans* 45, *Phascolarctobacterium_A succinatutens_B* 44, *Capnocytophaga gingivalis* 14 and
    *Sutcliffiella_A horikoshii_C* 12.
- *Quality filter:* CheckM2 completeness ≥ 90% and contamination ≤ 5%, and NCBI Complete Genome or Chromosome
  or at most 100 contigs.
- *Source:* NCBI genomic FASTA by GTDB accession (NCBI datasets).

## IRG calls

The same as A2 and A19: pyrodigal in single mode, then IIGP from `irg_search_5.hmm`. An IRG has score ≥ 60
bits, length 300–450 aa, a match starting within the first 120 residues, and a complete gene. A genome is
IRG+ if it has at least one IRG, and IRG− otherwise.

## Working set per species

- *Which genomes:* all IRG+ genomes, plus up to 300 IRG− genomes, drawn at random (seed `20261223:<species>`)
  when there are more.
- *Which species:* only those with at least 1 IRG+ and at least 5 IRG− genomes go on.
- *Defense calls:* DefenseFinder and PADLOC on the working set, with the same versions, models and primary
  definition as A14.
- *Gene families:* MMseqs2 easy-cluster of the species' proteins at 80% identity and 80% coverage (cov-mode 0).

## Spots

- *Core family:* present in at least 90% of the working-set genomes, and in one copy in at least 90% of them.
- *Spot:* the stretch between two core genes that are next to each other in the order of core genes on a
  contig. It is named by the pair of core families, in either order.
- *Found in a genome:* both core genes are single-copy in that genome and on the same contig, with at most
  60 genes between them.

**The IRG spot.**
- In each IRG+ genome, take the nearest core gene on each side of the IRG, on the same contig and within 30
  genes.
- The species' IRG spot is the pair seen in the most IRG+ genomes. A tie goes to the pair of the IRG+ genome
  with the lowest accession.
- Other IRG spots are reported, not tested.

**Scored genomes.** Only IRG− genomes in which the spot is found ("informative genomes").

**Measures for a spot.**
- *d:* defense occupancy, the share of informative genomes with at least one primary defense gene between
  the two core genes.
- *a:* accessory occupancy, the share with at least one gene there.
- *m:* mean size, the mean number of genes there.

**Control spots.**
- *Pool:* every other spot of the species.
- *Eligible:* found in at least half as many IRG− genomes as the IRG spot, and with no IRG in any working-set
  genome.
- *Matched:*
  - a within ±0.15 of the IRG spot's;
  - m between half and twice the IRG spot's (if the IRG spot's m is below 1, m ≤ 2).
- *If fewer than 10 match:* widen to ±0.25 and a factor of 3.
- *If still fewer than 10:* the species drops out, and this is reported.

**A qualifying species.** At least 1 IRG+ genome that defines the IRG spot, at least 5 informative IRG−
genomes, and at least 10 matched control spots.

## Statistic and verdicts

- *Per species:* u = the IRG spot's mid-rank percentile of d among its matched controls. Controls with
  lower d count 1, ties count ½, and the total is divided by the number of controls.
- *Primary:* U = the mean of u over qualifying species. With no hotspot, U is about 0.5.
- *Test:* 10,000 null draws (seed 20261223).
  - In each draw, every species gets a pseudo-focal spot picked at random from its controls plus its IRG spot.
  - That spot's u is computed against the others.
  - p is the share of draws with U at least the observed U, counting the observed value as one draw.
- *Verdicts:*
  - **Underpowered** if fewer than 5 species qualify.
  - **Hotspot supported** if U ≥ 0.75 and p < 0.01.
  - **Not a hotspot** if U ≤ 0.60.
  - **Inconclusive** otherwise.

**Reported with it.**
- For each species: its genomes, IRG+ count, informative genomes, d of the IRG spot, median d of its
  controls, u, and the number of controls.
- The ratio of the mean IRG-spot d to the mean control d.
- U with each genus left out in turn. Most species are in *Acinetobacter* and *Aeromonas*, so species are not
  independent.
- The defense systems found at the IRG spot in IRG− genomes, and whether they match the systems next to the
  IRG in IRG+ genomes.
- Defense genes other than the IRG at the IRG spot in IRG+ genomes.
- Species that dropped out, and why.

## Known before this test (disclosure)

- *Stage 2B (A15)* looked only at IRG presence, in 13 species (319 NCBI genomes):
  - IRGs are in nearly all *Acidaminococcus* genomes, so these species may drop out here;
  - IRGs are rarer than matched genes in *Phascolarctobacterium_A* and *Paraburkholderia hospita*.
  - No spot or defense content was examined.
- *A19 R1* found IRGs in 5 *A. baumannii* genomes of its set.
  - Restriction–modification type II/IIG genes sit within 10 genes of the IRG in 3 *Acinetobacter* species.
  - Belisama sits next to the IRG in 2 *Aeromonas* species.
  - Those are IRG+ genomes; this test scores only IRG− genomes.
