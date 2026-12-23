# Function strand: powered replication, partner systems, jumbo-phage spacers (amendment A19)

Written 2026-12-23, before any of the data below were downloaded or computed. The user asked to make the
defense link the paper's real finding without redoing what the Conjecture 279 page already did. That page
covers the origin trees, placement tests, structures, the residue-106 and insertion analyses, and a PADLOC
run with no numbers reported. Everything here is CPU only.

## R1. Powered replication of the defense link (the gate)

**Why.** The held-out test (A18 H) had little power: median 4 neighbours per IRG. This test uses new,
well-assembled genomes.

**Genomes.**
- *Taxa:* GTDB r232 genomes in the 119 IRG genera (GTDB genus), from GTDB species with no Stage 1 or
  held-out IRG genome.
- *Assembly:* NCBI level Complete Genome or Chromosome, or at most 50 contigs.
- *Quality:* CheckM2 completeness ≥ 90% and contamination ≤ 5%.
- *Expected size:* the feasibility count (no outcome data) found 3,320 complete or chromosome-level genomes
  and 6,415 drafts with at most 50 contigs, before the CheckM2 filter. Together they cover about 2,700
  species in 51+ genera.
- *Source:* NCBI genomic FASTA, by the GTDB accession, through the NCBI datasets tool.

**IRG calls (unchanged from A2).**
- *Gene calls:* pyrodigal in single mode, trained per genome on contigs ≥ 1,000 nt.
- *Search:* hmmsearch with IIGP from `data/hmm/irg_search_5.hmm`.
- *An IRG:* full-sequence score ≥ 60 bits, length 300–450 aa, match starting within the first 120
  residues, and a complete gene (no partial end).

**Loci.**
- *Which genome:* per GTDB species, the IRG-carrying genome with the fewest contigs (ties go to the lowest
  accession).
- *Which genes:* every IRG in that genome is a locus.
- Species without an IRG-carrying genome add no loci.

**Defense calls.** DefenseFinder and PADLOC, with the same versions, models and primary definition as A14.

**Families.**
- *Method:* per genus, MMseqs2 at 30% identity and 80% coverage, cov-mode 0, as in Stage 1.
- *Input:*
  - the genus's non-IRG GTDB representatives (the existing `genus_faa`), minus the representatives of
    species that contribute a new genome;
  - the chosen new genomes;
  - the Stage 1 and held-out IRG genomes of that genus.
- *Prevalence:* the number of genomes in the family.

**Matched genes and test.**
- *Matching:* Stage 1 rules unchanged:
  - defense window ±10 genes;
  - prevalence within max(1, 0.5n);
  - length ±30%;
  - available neighbours ±2;
  - not within 10 genes of an IRG, not defense, and not in a family that holds any IRG of the genus;
  - up to 20 per locus, seed 20261223 + locus.
- *Primary loci:* genera with ≥ 5 species representatives, and loci with ≥ 3 matched genes.
- *Statistic:* Bar 1's genus-averaged R, with 10,000 within-locus permutations; p is one-sided.
- *Verdicts (Stage 1's):*
  - **Replicates** if R ≥ 2 and p < 0.01.
  - **Fails** if R ≤ 1.5.
  - **Inconclusive** otherwise.
- *What follows:*
  - If it fails, the defense strand stops and the modest write-up follows.
  - If it replicates, the defense link is the paper's centre.

**Power, stated before defense calls are read.**
- *How it is computed:* after the gene calls and before any defense call is opened, I compute the number of
  loci expected to carry a defense gene if they behave like Stage 1 IRGs. This uses the per-neighbour rate
  q = 0.0102 (A18 H model).
- If that expectation is below 10, the result is also labelled underpowered.

**Reported with it.**
- All loci, whatever the genus size.
- Asp-type against Glu-type IRGs.
- R with each genus left out in turn (the minimum).
- The number of species and loci per genus.

## R2a. Do IRGs sit next to CRISPR-Cas and restriction systems in particular?

**Why.** The conjecture's first follow-up proposes that bacterial IRGs break open jumbo-phage shells to
expose phage DNA "to CRISPR nucleases and restriction enzymes". If so, IRGs should sit next to those
systems more than next to other defense systems.

**Data.** Stage 1's primary loci and their matched genes (A14 Bar 1; `results/defense2/matched.tsv`), with
the same defense calls.

**Classes.**
- *CR (CRISPR-Cas):* DefenseFinder type `Cas`, or a PADLOC system starting `cas_`.
- *RM (restriction–modification):* DefenseFinder types `RM_Type_*`, or PADLOC `RM_type_*`.
- *OTHER:* any other primary defense gene.
- A neighbourhood can fall in several classes.

**Statistic.**
- For each class X, "has X" means a class-X gene lies within ±10 genes. R_X is Bar 1's genus-averaged R
  for that class.
- *Primary:* Q = R_(CR or RM) / R_OTHER, with a 95% interval from 10,000 bootstrap resamples of genera
  (seed 20261223).

**Verdicts.**
- **Supports the proposed partners** if Q ≥ 1.5 and the interval's lower end is above 1.
- **Against** if Q ≤ 0.67 and the interval's upper end is below 1.
- **Not distinguished** otherwise.

**Reported with it.** R_CR, R_RM and R_OTHER, each with its interval; and the CR and RM subtypes near IRGs.

**Known before this test (disclosure).**
- A16's robustness check (T4) found that R stays at 3.10 when restriction–modification genes are dropped
  from the defense definition, and at 2.77 without type I RM. So RM does not drive the link, and an
  RM-driven result is unlikely.
- No CRISPR-Cas breakdown has been seen before.

## R2b. Do bacteria with IRGs keep more CRISPR memories of jumbo phages?

**Why.** If IRGs work against jumbo phages, bacteria that carry them should meet jumbo phages more often.
Their CRISPR spacers, short pieces of past phages, should then include jumbo phages more often.

**Genomes.**
- *Pool:* the R1 genome set, one genome per species.
  - Species with an IRG: the R1 chosen genome.
  - Species without one: the genome with the fewest contigs (ties go to the lowest accession).
- *Genera:* only genera with at least one species of each kind.

**Spacers and phages.**
- *CRISPR arrays:* MinCED 0.4.2 with default settings; spacers are deduplicated within each genome.
- *Phage genomes:* NCBI Virus, complete Caudoviricetes genomes, downloaded on the run date.
- *Jumbo phage:* a genome of at least 200,000 bp.
- *A spacer match:* BLAST+ `blastn-short` with at least 95% identity over at least 95% of the spacer length.

**Statistic.**
- *Per genome:* J = spacers matching a jumbo phage ÷ spacers matching any phage. This uses only genomes with
  at least one phage-matching spacer, called informative genomes.
- *Across genera:* D = the mean over genera of (mean J for IRG genomes − mean J for non-IRG genomes). Genera
  need at least one informative genome of each kind.
- *Test:* 10,000 permutations of the IRG labels within genera; p is one-sided.

**Verdicts.**
- **Underpowered** if fewer than 15 informative IRG genomes.
- **Supports a jumbo-phage link** if D > 0 and p < 0.05.
- **No signal** otherwise.

**Reported with it.**
- The share of genomes with any CRISPR array.
- The share with any jumbo-phage spacer, as a genus-stratified Cochran–Mantel–Haenszel odds ratio.
- The same J comparison for non-jumbo phages (a specificity control).
- The hosts of the matched jumbo phages.

## Order

1. R2a first: its data are already in hand.
2. Then the R1 download, gene calls, the power figure, defense calls, families and the test.
3. Then R2b, on the same genomes.

---

## R2a result (run 2026-12-23, `scripts/defense7_partner.py`, `results/defense7/partner.json`)

**Check.** The class "any defense" reproduces Stage 1 Bar 1 exactly: 178 loci in 70 genera, R = 2.866.

| Class within ±10 genes | IRG loci with it | IRG rate | Matched-gene rate | R (95% genus bootstrap) | Permutation p |
|---|---|---|---|---|---|
| CRISPR-Cas (CR) | 0 | 0.000 | 0.006 (14 / 3,386) | 0.00 (0–0) | 1.0 |
| Restriction–modification (RM) | 9 (9 genera) | 0.103 | 0.034 | 3.01 (1.08–6.52) | 0.004 |
| Other defense (OTHER) | 24 (21 genera) | 0.234 | 0.071 | 3.32 (1.95–5.23) | 0.0001 |
| CR or RM | 9 | 0.103 | 0.039 | 2.62 (0.95–5.51) | 0.008 |
| Any defense | 27 (24 genera) | 0.265 | 0.093 | 2.87 (1.75–4.40) | 0.0001 |

**Primary:** Q = R_(CR or RM) / R_OTHER = **0.79** (95% interval 0.31–1.61). **Verdict: Not distinguished.**
The point estimate leans the other way: other defense systems are at least as enriched as the proposed
partners.

**Reported with it.**
- *CRISPR-Cas:* no IRG locus has a Cas gene within 10 genes. Background is 0.4% of matched genes, so about
  one locus would be expected by chance. This is descriptive, not a pre-registered test: if IRGs sat next to
  CRISPR-Cas at three times background, as they do for defense in general, about 3 loci would be expected,
  and seeing none would have a chance of about 5%.
- *RM subtypes at IRG loci:* almost all are type I (DefenseFinder RM_Type_I at 7 loci, PADLOC RM_type_I at
  6). Single loci have type IIG and type III.
- *Class mix at the 27 IRG loci with any defense:* 18 have OTHER only, 6 have OTHER and RM, and 3 have RM
  only.
- *Sensitivity:*
  - Reading OTHER as "any non-CR/RM label" gives the same Q, 0.79.
  - Counting DefenseFinder type IV and McrBC as RM gives Q 0.87 (0.39–1.78).
  - Neither changes the verdict.

**Plain reading.** IRGs sit next to defense genes in general. They do not sit next to CRISPR-Cas at all, and
they sit next to restriction systems no more than next to other systems. The specific partners the
conjecture's follow-up proposes are not singled out.

## R1 power figure (written 2026-12-23 after gene calls, before any defense call was made)

- *Genomes:* 9,338 of 9,341 downloaded and called. Three accessions had no FASTA at NCBI.
- *IIGP hits:* 20 proteins score ≥ 60. Three are 898-aa *Capnocytophaga granulosa* fusions, excluded by length.
- *IRGs:* 17 genes in 17 genomes, from **11 species in 6 genera**:
  - *Aeromonas*, 4 species;
  - *Acinetobacter*, 3 species (*A. baumannii*, *A. oleivorans* and *A. pittii*);
  - one species each of *Sutcliffiella_A*, *Comamonas*, *Capnocytophaga* and *Phascolarctobacterium_A*.
- *Loci:* 11, one genome per species.
- *Median neighbours:* 20 within ±10 genes.
- **Expected loci with a defense gene if they behave like Stage 1 IRGs: 2.04 (< 10) → R1 is underpowered.**
- *R2b pool:* 11 IRG and 263 non-IRG species in the 6 genera. That is fewer than 15 IRG genomes in total, so
  R2b is necessarily **underpowered** by its own rule.

**Why so few (a design error, disclosed).**
- The feasibility check counted genomes but did not estimate how many would carry an IRG.
- Excluding every species with a Stage 1 or held-out IRG genome removes most IRG-carrying species, because
  IRG carriage runs largely within species.
- In the Stage 1/held-out genera, 245 of 5,100 species representatives (4.8%) carry an IRG. In the new
  species it is 11 of 2,200 (0.5%).
- Within *A. baumannii*, 5 of its genomes in the set carry an IRG. So the gene can be strain-variable.

The pre-registered steps continue (defense calls, families, test) and are reported with the underpowered
label.
