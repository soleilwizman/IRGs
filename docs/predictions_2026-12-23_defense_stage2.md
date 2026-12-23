# Defense neighbourhood, Stage 2: do IRGs move around more than equally rare genes? (amendment A15)

Written 2026-12-23, after Stage 1 and before any Stage 2 number was computed. The user approved it
("yes start!", 2026-12-23). CPU only. Nothing here changes a recorded verdict.

**Why.** Defense genes tend to come and go. Related genomes carry them in different genomic
neighbourhoods, because they move with mobile elements or sit in islands whose content turns over.
Stage 2 asks whether IRGs show that turnover more than genes that are just as rare.

**Change from the plan given to the user.** The plan was to compare strains within a species. Only
13 IRG species have at least 10 genomes in GTDB r232, and they come from just 6 genera, mostly
*Acidaminococcus*. That is too thin for a planned test. So the planned test (2A) asks the same
question across species within each genus, using the 4,342 GTDB species representatives already
extracted and clustered in Stage 1. The strain-level check (2B) is kept as a description.

**What I already know.** From Stage 1:
- the families, genus prevalence and matched genes of every locus;
- that Asp-type IRGs often sit next to a short IRG-like GTPase;
- that no IRG matches any DefenseFinder or PADLOC model.

I have not computed any cross-species neighbourhood comparison.

## 2A. Planned: neighbourhood conservation across species within a genus

**Data.**
- *Proteomes and families:* the Stage 1 per-genus proteomes and MMseqs2 families (30%/80%). Gene
  order comes from the prodigal-style ids (contig_index) of GTDB and pyrodigal proteins.
- *Loci:* the 178 Stage 1 loci in 70 genera (genera with ≥ 5 species representatives and ≥ 3 matched genes).

**Neighbourhood conservation of a family F in genus G.**
- *Copies:* one copy of F per species representative of G, the one with the most available neighbours.
- *Skipped copies:* any copy with fewer than 10 of its 20 possible neighbours on the contig.
- *Neighbourhood:* the set of family ids of the ±10 genes around the copy, leaving out members of F.
- *C(F):* the mean pairwise Jaccard similarity of those sets over all pairs of copies. F is scored
  only if at least 3 copies remain.

**Values per genus.**
- *IRG value:* the mean C over the genus's distinct scored IRG families.
- *Null value:* the median C over the distinct scored families of those loci's Stage 1 matched genes.
  At least 3 scored matched families are needed, otherwise the genus is dropped.

**Test.** Paired one-sided Wilcoxon signed-rank across genera, IRG lower.
- **PASS** ("IRGs move around more than equally rare genes"): p < 0.01 and the median over genera
  of (IRG − null) < 0.
- **Opposite:** the median difference is > 0.
- **No clear difference:** anything else.
- At least 10 genera are needed, or the result is "too few genera".

**Reported with it.**
- Asp-type and Glu-type IRG families separately.
- The housekeeping GTPase families (Era/Der/EngB, from the 2a loci) as a reference, with no test.
- How many genera and families were scored or dropped, and why.

## 2B. Descriptive: strains within species

**Species and genomes.**
- *Species:* the 13 GTDB r232 species holding a Stage 1 IRG locus that have at least 10 genomes in GTDB r232.
- *Genomes:* up to 50 per species, drawn at random with seed 20261223 + species. Downloaded from
  NCBI (datasets, genome FASTA), with genes called by pyrodigal as in Stage 1.

**Orthologs.** In each genome, the best hit with ≥ 70% identity and ≥ 80% coverage of both proteins
to each of these, from the species' IRG genome:
- the IRG;
- each of its Stage 1 matched genes;
- its housekeeping GTPase.

**Per species.**
- *Prevalence:* the share of genomes carrying each gene.
- *Neighbourhood conservation:* among the genomes carrying the gene, the mean pairwise Jaccard of
  their ±10 neighbour families. Families here are MMseqs2 70%/80% over the species' proteomes.

**Reported.** IRG against the median matched gene and against the housekeeping gene, with how many
of the 13 species show the IRG as patchier and less conserved. There is no pass rule.

**Already known, to be quoted.** Before this project, only one of 170 complete *V. parahaemolyticus*
genomes held a full-length IRG.

## Stage 2 verdict

- *2A PASS:* IRGs carry the turnover signature too, so with Stage 1 they behave like defense genes in
  every computational test set out.
- *Opposite or no clear difference:* the defense claim rests on Stage 1 alone, which is reported
  as such.

## Results (added 2026-12-23, after computing)

**2A (planned): "opposite" by the rule, which in practice means no difference.**
- *Coverage:* 19 of 70 genera could be scored. In 51 genera no IRG family had at least 3 copies with
  10 or more neighbours; 45 genera had fewer than 3 scored matched families.
- *Result:* IRG families have a median neighbourhood conservation of 0.225; matched rare-gene
  families 0.144; housekeeping families 0.43 (reference, 70 genera). The paired median difference
  (IRG − null) is +0.013, with p = 0.79 for "IRG lower".
- *Asp-type:* +0.069 (10 genera), p = 0.97.
- *Glu-type:* too few genera (9).
- *Caveat:* the scored IRG families are the more widespread ones, which may also be the less
  mobile ones. Matched families were chosen on the same prevalence.

**2B (descriptive), strains within 13 species** (up to 50 NCBI genomes each, 319 downloaded).

| Species | Strains | Share with IRG | Matched genes (median) | Housekeeping |
|---|---|---|---|---|
| 7 *Acidaminococcus* species | 9–50 each | 0.95–1.00 | 0.89–1.00 | 0.89–1.00 |
| *Cyanobium* sp014191755 | 13 | 0.85 | 0.42 | 0.92 |
| *Cyanobium* sp041181185 | 16 | 0.81 | 0.94 | 0.94 |
| *Aeromonas popoffii* | 12 | 0.08 | 0.08 | 1.00 |
| *Phascolarctobacterium_A succinatutens_B* | 50 | 0.08 | 0.26 | 0.92 |
| *Paraburkholderia hospita* | 18 | 0.00 | 0.25 | 1.00 |
| *Flavobacterium viscosum* | 49 | 0.00 | 0.00 | 0.92 |

- *Patchier than matched genes:* in 3 of 13 species.
- *Less conserved neighbourhood than matched genes:* in 6 of the 10 species where both could be scored.
- *Pattern:* in four species from four genera the IRG is found in few or none of the other strains.
  In *Acidaminococcus* it is nearly universal within each species.
- *Correction to that pattern (added on re-reading the per-species rows):* in *Aeromonas popoffii* and
  *Flavobacterium viscosum* the matched rare genes are just as absent (0.08 and 0.00). So the reference
  genome simply carries a lot of content its sister strains lack; the IRG is not special there. The IRG
  is clearly rarer than its matched genes only in *Phascolarctobacterium_A* (0.08 vs 0.26) and
  *Paraburkholderia hospita* (0.00 vs 0.25). Prevalence counts the downloaded NCBI genomes, which may
  or may not include the reference itself.

**Stage 2 verdict.** IRGs show no more neighbourhood turnover than equally rare genes, so the defense
claim rests on Stage 1 alone. Stage 1 showed that IRGs sit near known defense genes about 3× more
often than equally rare genes, but they do not move around more than such genes do.
