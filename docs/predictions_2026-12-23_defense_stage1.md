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

## Results (added 2026-12-23, after the readout)

**Runs** (results/defense2/stdout.txt).
- *Genomes and tools:* 217 genomes; DefenseFinder 3.0.0 (models 3.1.0) and PADLOC 2.0.0 finished on all 217.
- *Families:* all 105 genera clustered (4,342 species representatives).
- *Loci:* all 226 IRG loci matched to a called gene. For Bar 1, 44 loci were dropped because their
  genus has fewer than 5 species representatives, and 4 because they had fewer than 3 matched
  genes. 178 loci in 70 genera remain, with 3,386 matched genes.
- *IRGs called defense:* no IRG is itself called part of a defense system.

**Deviation.** DefenseFinder ran with `--db-type gembase`, so that systems cannot span contigs in a
whole-genome protein file. 2a's windows were single contig pieces and did not need it. The protein
ids (contig_index) are already in that format.

| Bar | Result | Verdict |
|---|---|---|
| 1, fair comparison | 26.5% of IRG loci have a known defense gene within 10 genes, against 9.3% of matched rare genes. R = 2.87, p = 1 × 10⁻⁴ (the smallest possible with 10,000 permutations) | **PASS** |
| 2, independent lineages | 30 genera in 9 phyla | **PASS** |
| 3a, recurrent system | Type I restriction–modification in 7 genera; null 95th percentile 5 | **PASS** (narrow) |
| 3b, recurrent partner | One partner family in 21 genera; null 95th percentile 7 | PASS as computed; see below |

**Stage 1 verdict: behaves like a defense gene (pending Stage 2).**

**Reported with it.**
- *Secondary definition (PADLOC candidates counted):* R = 2.29, p = 2 × 10⁻⁴, PASS.
- *Asp-type IRGs:* R = 4.54 (33% vs 7%, 38 genera), p = 5 × 10⁻⁴.
- *Glu-type IRGs:* R = 1.61 (18% vs 11%, 32 genera), p = 0.09, inconclusive.
- *Small genera (fewer than 5 representatives):* R = 3.58, p = 0.005.

**What the 3b partner is (descriptive, added after the readout).** The partner family is a short
GTPase:
- *Size and motif:* 35 genes, median 216 aa. All carry a P-loop (GxxxxGK[ST]).
- *Homology:* all match the scored IRGs (33–37% identity over 130–180 aa). In the PDB, its best hits
  are a mouse IRG (TGTP2) and EngB.
- *Position:* in all 35 it sits directly next to the IRG, on the same strand, and every one of these
  IRGs is Asp-type.
- *Link to defense:* only 8 of these 35 loci have a known defense gene nearby.

So the partner is an IRG-like paralog that the IRG-family exclusion missed, because at about 216 aa
it fails the 80% coverage rule against full IRGs (about 350 aa). It is therefore not an independent
defense signature. On the intent of the rule, Bar 3 rests on 3a alone, which passes narrowly. The
pairing itself is a new descriptive observation: Asp-type bacterial IRGs often come as a two-gene
unit with a short IRG-like GTPase. Animal IRGs also work in pairs of types, but that parallel is
speculation.

**Reading.**
- Against genes that are just as rare in their genus, IRG neighbourhoods still hold about 3× more
  known defense genes. They do so across 30 genera and 9 phyla. The 2a enrichment is therefore not
  explained by IRGs being rare genes.
- The signal comes from Asp-type IRGs. For Glu-type IRGs the result is inconclusive.
- The specific-system evidence is thin: Type I restriction–modification in 7 genera.
- Stage 2 (within-species patchiness) is still to run.
