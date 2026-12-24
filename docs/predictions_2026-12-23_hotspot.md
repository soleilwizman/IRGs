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

---

## Result (run 2026-12-23, `scripts/defense8_analyze.py`, `results/defense8/readout.json`, `species.tsv`)

**Runs.**
- *Downloads:* 8,545 of 8,546 genomes. *Gene calls:* all 8,545.
- *Working set:* 1,661 genomes in 11 species, with DefenseFinder, PADLOC and the pangenome done for all.
- *Out before scoring:* the 3 *Acidaminococcus* species, where every genome carries an IRG.
- *Out by the rules:* 2 species whose IRG is not flanked by core genes within 30 genes (*A. pittii*,
  *Sutcliffiella_A horikoshii_C*).
- **9 species qualify.**

| Species | Genomes (IRG+) | Informative IRG− | d at IRG spot | Control d (median) | Controls | u |
|---|---|---|---|---|---|---|
| *Acinetobacter baumannii* | 309 (9) | 274 | 0.011 | 0.000 | 2,733 | 0.996 |
| *Acinetobacter oleivorans* | 40 (1) | 38 | 0.026 | 0.000 | 16 | 0.844 |
| *Aeromonas dhakensis* | 240 (1) | 216 | 0.134 | 0.100 | 16 | 0.563 |
| *Aeromonas hydrophila* | 302 (2) | 281 | 0.249 | 0.000 | 34 | 0.794 |
| *Aeromonas rivipollensis* | 51 (1) | 43 | 0.349 | 0.000 | 29 | 0.897 |
| *Aeromonas veronii* | 301 (1) | 271 | 0.328 | 0.000 | 60 | 0.917 |
| *Capnocytophaga gingivalis* | 14 (1) | 13 | 0.154 | 0.000 | 16 | 0.906 |
| *Comamonas acidovorans* | 45 (1) | 39 | 0.128 | 0.000 | 93 | 0.957 |
| *Phascolarctobacterium_A succinatutens_B* | 44 (4) | 35 | 0.029 | 0.000 | 1,419 | 0.994 |

**Primary:** U = **0.874**, p = **0.0001** (10,000 draws), 9 species. **Verdict: Hotspot supported.**

**Reported with it.**
- *Effect size:* the mean d at the IRG spot is 2.6 times the mean d of the matched controls.
- *Leave one genus out:* U ranges from 0.859 (without *Phascolarctobacterium_A*) to 0.939 (without
  *Aeromonas*).
- *Defense systems at the IRG spot in IRG− genomes:*
  - *Aeromonas*: Paris, Shedu, Hachiman, Lamassu, Retron, Septu, Gabija, Rugutis, Dsr, NLR and type IV
    restriction.
  - *A. baumannii*: McrBC, Septu and RM type II.
  - *Comamonas*: CBASS and Septu.
  - *Capnocytophaga*: one genome with RM type IIG and Eleos, a dynamin-family defense protein.
  - *Phascolarctobacterium_A*: one genome with CRISPR-Cas.
- *Shared with the IRG's own neighbours:* only in *A. baumannii*.
  - In all 6 IRG+ genomes with the spot, the IRG sits there with McrBC and RM type II, so it rides in a
    restriction cassette.
  - Two of the 3 IRG− genomes with defense at the spot carry McrBC.
  - In the other species the IRG+ genomes have no other defense gene at the spot: the IRG fills the slot that
    other strains fill with other systems.

**Caveats.**
- *Species are not independent:* 6 of the 9 are in *Acinetobacter* or *Aeromonas*.
- *Thin definitions:* in 6 species the IRG spot rests on one IRG+ genome.
- *Rank, not size:* u ranks without regard to how big the effect is. In *A. baumannii* and
  *Phascolarctobacterium_A* the spot is almost always empty. Their u near 1 rests on 3 and 1 IRG− genomes with
  defense there, against controls that almost never have any.

## Checks (post hoc, not pre-registered; `scripts/defense8_checks.py`, `results/defense8/checks.json`)

**A. Misclassified IRG−?**
- In none of the 215 IRG− genomes with defense at the IRG spot does the spot hold an IRG fragment: no IIGP
  hit ≥ 20 bits and no member of an IRG's pangenome family.
- U is unchanged (0.874).

**B. Is any rare gene's spot like this?**
- *Comparison set:* the spots of other accessory families in the same prevalence band as the IRG, which
  exclude defense genes, the IRG family and anything at the IRG spot. Up to 200 per species; 47–98 were
  scorable.
- *How they score:* the same way as the IRG spot, with d taken in genomes lacking the family and the same
  matched controls.
- *Rare non-defense genes:* mean u 0.53–0.66 per species. Spots of rare genes are only mildly defense-rich.
- *The IRG spot:* at the 81st percentile of those spots on average (V = 0.81, p = 0.0007 by the same
  pseudo-focal draws).
- *Positive control, rare defense-gene families:* mean u 0.71–0.88 per species. The IRG (U 0.874) scores like
  a defense gene, not like an ordinary rare gene.

**Plain reading.** Within a species, when a strain lacks the IRG, the IRG's spot often holds other defense
systems instead. Known defense genes show this pattern and ordinary rare genes mostly do not. This is the
strongest evidence in this project that bacterial IRGs belong to the defense-gene repertoire. It is still
computational: it shows where IRGs live, not what they do.

## A20b. Are the IRG spots of different species the same locus? (written 2026-12-24, before computing)

**Why.** If several species' IRG spots descend from one ancestral locus, those species count as one hotspot,
not several.

**Rule.**
- *Same locus:* species A and B (any genera) share a locus if both of A's IRG-spot anchor proteins have their
  best hit in one of B's IRG+ genomes within 30 genes of an IRG of B, or the same with A and B swapped.
  - The anchor proteins are the representative sequences of A's two anchor families.
  - A best hit must have ≥ 40% identity over ≥ 80% of the anchor (MMseqs2 easy-search, default sensitivity).
- *Units:* species linked this way form connected groups. Each group is one unit.

**Re-scored statistic.**
- U_units = the mean over units of the mean u of the unit's species.
- The null is the same as before: one pseudo-focal draw per species, averaged within a unit and then across
  units, over 10,000 draws.
- The verdict thresholds are unchanged, applied to U_units, with **Underpowered** if fewer than 5 units.

**Reported with it.** The identity between the IRGs of linked species.

### A20b result (run 2026-12-24, `scripts/defense8_locus.py`, `results/defense8/locus.json`)

**Links.** Two pairs of species share an IRG locus, both in *Aeromonas*:
- *A. dhakensis* with *A. hydrophila*: their IRGs are 99.1% identical.
- *A. rivipollensis* with *A. veronii*: 84.6% identical.

That gives **7 units**.

**Re-score.** U_units = **0.897**, p = **0.0001**. **Verdict: Hotspot supported** (unchanged).

**Reported with it.**
- The *Acinetobacter baumannii* and *A. oleivorans* IRGs are 95.5% identical but sit at different loci.
- The *A. hydrophila* and *Comamonas acidovorans* IRGs are 77.7% identical, although the species are in
  different classes (Gamma- and Betaproteobacteria).
- Near-identical IRGs at different loci and in distant hosts point to recent horizontal transfer.

## Corrections (2026-12-24, found while fact-checking the preprint draft against results/defense8)

- *Capnocytophaga (result section):* the RM type IIG system and Eleos are in two different IRG− genomes, not one
  (checks.json: GCF_002302415.1 has RM type IIG; GCF_035282545.1 has Eleos).
- *A. oleivorans (result section):* its one IRG+ genome also has another defense gene at the IRG spot
  (readout.json `irg_pos_spot_defense_other_than_irg` = 1.0). The only system within 10 genes of that IRG is RM
  type II, so the IRG probably shares its spot with a restriction system there too. "In the other species the IRG+
  genomes have no other defense gene at the spot" holds for the seven non-*Acinetobacter* species.
- Neither changes any statistic or verdict.

## Corrections (2026-12-24, second fact-check of the preprint draft)

- *Host taxonomy (A20b section):* "different classes (Gamma- and Betaproteobacteria)" uses NCBI taxonomy. In
  GTDB r232, which the rest of this record uses, *A. hydrophila* (o__Enterobacterales) and *Comamonas acidovorans*
  (o__Burkholderiales) are both in c__Gammaproteobacteria, so they differ in order, not class. The 77.7% identity
  and the horizontal-transfer reading stand.
- *What fills the spot:* the one IRG− *A. oleivorans* genome with defense at the spot carries Septu
  (readout.json `systems_at_irg_spot_in_irg_neg`); the systems list above leaves it out.
- Neither changes any statistic or verdict.
