# Defense neighbourhood, Stage 1: IRGs against matched rare genes (amendment A14)

Written 2026-12-23. The user approved it ("yes", 2026-12-23). No tool has been run for it yet.
CPU only, on Chimera. Nothing here changes the recorded 2a verdict (negative).

**Why.** In 2a, IRG neighbourhoods held about 4× more defense genes than random loci. But random
loci are mostly core genes, and defense genes cluster in the variable parts of genomes, so any
rare gene could show the same enrichment. Stage 1 asks whether IRGs sit near known defense genes
more often than other genes that are just as rare in their genus.

**What I already know.** From 2a: 41 of 226 IRG loci have a defense gene within 10 genes (2a's
definition, which counts PADLOC candidate systems). I also know the systems named in the ranked
table. Nothing is known yet about matched genes.

## Data

**Genomes.**
- The 217 GTDB r232 species-representative genomes that hold the 226 scored IRGs (A7).
- Genes are called with pyrodigal on the whole NCBI assembly (single mode, table 11), as in 2a.
  The focal IRG is the called gene matched to the GTDB protein as in 2a.

**Defense annotation, run on each whole genome.**
- *Tools:* DefenseFinder (as in 2a: --skip-model-version-check, same model folder) and PADLOC
  (same version as 2a).
- *Known defense gene (primary):* a gene in any DefenseFinder system, or in any PADLOC system
  other than DMS_other and other than the PADLOC candidate systems (PDC-*). Candidates are
  unvalidated, so they are left out of "known".
- *Secondary:* 2a's definition, with PDC-* counted, reported beside the primary.

**How rare each gene is.**
- *Families.* For each IRG genus, MMseqs2 clusters the proteins of all GTDB r232 species
  representatives in that genus (easy-cluster, --min-seq-id 0.3, -c 0.8, --cov-mode 0). For IRG
  genomes, their pyrodigal proteins are used in place of the GTDB proteins.
- *Prevalence.* The number of species representatives in the genus with at least one member of
  the gene's family.

**Neighbourhood.** The 10 called genes on each side of the focal gene on the same contig (fewer
at contig ends), focal gene excluded. "Available neighbours" = how many exist, 0–20.

## Matched rare genes

For each IRG locus, candidates are genes in the same genome that meet all of these:
- *Prevalence:* the number of species carrying the family is within max(1, 0.5 × the IRG's) of
  the IRG family's number.
- *Length:* protein length within ±30% of the IRG's.
- *Neighbours:* available neighbours within ±2 of the IRG's.
- *Distance:* not within 10 genes of any scored IRG.
- *Not defense:* not itself a known defense gene (primary definition).
- *Not an IRG:* not in an IRG's family.

Up to 20 candidates are drawn at random (seed 20261223 + locus). A locus with fewer than 3
candidates is dropped.

**Genera.** The primary test uses genera with at least 5 species representatives (71 of 105), so
prevalence means something. Loci from smaller genera are reported separately.

## Bars (all planned)

**Bar 1, fair comparison (primary).**
- *Per locus:* does the neighbourhood hold at least one known defense gene (yes/no).
- *Per genus:* IRG rate = share of its IRG loci with one; null rate = share of their matched genes
  with one.
- *Statistic:* R = (mean over genera of the IRG rate) / (mean over genera of the null rate).
- *Test:* 10,000 permutations within each locus. Each time, the focal gene is drawn uniformly from
  the IRG and its matched genes, and the rest serve as the null. p = (1 + number of permuted
  R ≥ observed R) / 10,001.
- *Verdicts:*
  - **Pass:** R ≥ 2 and p < 0.01.
  - **Stop:** R ≤ 1.5. The 2a enrichment is explained by IRGs being rare genes, and the defense
    claim is dropped.
  - **Inconclusive:** anything else.

**Bar 2, independent lineages.** Known defense genes next to IRGs in at least 10 genera from at
least 3 phyla. This uses all 105 genera.

**Bar 3, a defense-like signature (the Stage 1 parts).** Passes if 3a or 3b passes.
- *3a, a recurrent defense system.* For each system type (DefenseFinder type or PADLOC system),
  count the genera where it lies within 10 genes of an IRG; M = the largest count.
  - Null: 1,000 draws of one random matched gene per IRG locus, M computed the same way each time.
  - Pass: M ≥ 5 genera and M above the null's 95th percentile.
- *3b, a recurrent partner gene.* Cluster every protein within 3 genes of an IRG or of a matched
  gene (MMseqs2 30%/80%, all genera together). Leave out the focal genes and the IRG families.
  For each family, count the genera where it lies within 3 genes of an IRG; M = the largest count.
  - Null and pass rule as in 3a.
- *Stage 2 part.* The within-species check (patchy presence, varying sites) is Stage 2. It is
  pre-registered separately before any download.

**Stage 1 verdict.**
- *"Behaves like a defense gene (pending Stage 2)"* if Bars 1, 2 and 3 all pass.
- *"Stop"* if Bar 1 says stop.
- Otherwise each bar's result is reported as it stands.

**Reported with it.**
- The secondary defense definition.
- Glu-type and Asp-type IRGs separately.
- Loci from genera with fewer than 5 species representatives.
- How many IRGs are themselves called part of a defense system.
- How many loci were dropped, and why.
