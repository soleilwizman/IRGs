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
