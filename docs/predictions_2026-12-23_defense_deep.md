# Defense neighbourhood, deep dive: is it real, why, how strong (amendment A16)

Written 2026-12-23, after the user asked to "go deep" on the defense finding. No tool has been run
for any test below. CPU only (Chimera). Recorded verdicts of Stage 1 (A14) and Stage 2 (A15) stay
as they are.

**Starting point.**
- Stage 1: IRG neighbourhoods hold a known defense gene about 3× more often than equally rare genes
  from the same genomes (26.5% vs 9.3%, R = 2.87). The signal comes from Asp-type IRGs.
- Stage 2: IRGs show no more neighbourhood turnover than equally rare genes.

**Novelty check (2026-12-23, before this file).**
- No abstract or full text links bacterial IRGs to defense, and no IRG is in DefenseFinder or PADLOC.
- The closest work is a Bernheim-lab preprint of 2026-12-15 (bioRxiv 10.64898/2026.12.14.773793).
  It shows the Eleos GTPase system remodels phage membranes. It places animal IRGs in the same
  dynamin-related clade as Eleos, and notes that immune GTPases tend to sit in tandem gene arrays.
  It samples no bacterial IRGs ("Eleos and bacterial dynamin-like proteins represent the only
  bacterial families sampled").
- Our IRGs and their short partner score at most at generic-GTPase level against the five Eleos
  profiles (IRG best 63 bits; housekeeping GTPases up to 84). None of the 8 Eleos systems in the 217
  IRG genomes lies within 1,000 genes of an IRG.

## What stays the same as Stage 1

Unless a test says otherwise, it reuses Stage 1 unchanged:
- the same 217 genomes, gene calls, defense calls (primary definition) and per-genus families
  (MMseqs2 30%/80%);
- the same ±10-gene neighbourhood;
- the same matched rare genes (results/defense2/matched.tsv);
- the Bar 1 statistic R with 10,000 within-locus permutations;
- the primary genera (at least 5 species representatives).

## New annotation (fixed now)

**Pfam.**
- Pfam-A (current release, downloaded once), hmmsearch with `--cut_ga` on every protein of the 217
  genomes.
- Only the profiles named by the two rules below are used.

**Mobile-element marker.** A Pfam family whose description contains "integrase", "transposase",
"recombinase" or "resolvase" (case ignored).

**GTPase.** A Pfam family whose name is one of Dynamin_N, GTP_EFTU, MMR_HSR1, AIG1, Septin, Ras,
Arf, Roc, GBP, IIGP, FeoB_N, RsgA_GTPase, Gtr1_RagA, or whose description contains "GTPase",
"GTP-binding" or "GTP binding".

**Global families.** MMseqs2 easy-cluster of all proteins of the 217 genomes, with the same
parameters (30%/80%, cov-mode 0).

## Part 1: is it real?

**T1, island-matched control (primary for Part 1).** Defense genes cluster in variable genome
regions. If IRGs simply sit in such regions, any gene there would show the same enrichment.
- *Accessory share A(g):* among g's available neighbours that are clustered and are not known
  defense genes, the share whose family is in fewer than half of the genus's species representatives.
- *Matching:* candidates meet all Stage 1 criteria and also |A(candidate) − A(IRG)| ≤ 0.10. Up to 20
  per locus (seed 20261223 + locus + "T1"); loci with fewer than 3 are dropped.
- *Verdicts:*
  - **Pass** if R ≥ 2 and p < 0.01: not explained by variable regions.
  - **Explained** if R ≤ 1.5: the enrichment is explained by IRGs sitting in variable regions.
  - **Inconclusive** otherwise.
- *T1b (secondary):* as T1, but candidates must also match the IRG on "a mobile-element marker within
  ±10 genes" (yes/no). Same verdict words.

**T2, specificity: are other rare GTPases just as defense-linked?**
- *Comparator pool, per genus:* GTPase genes in that genus's IRG genomes that are rare. A rare
  family is present in no more than max(1, 1.5 × n) species, where n is the species count of the
  genus's most widespread IRG family.
- *Exclusions:* the IRGs themselves, any gene in an IRG family, members of the Stage 1 partner family,
  and known defense genes.
- *Statistic:* R_gtp = (mean over genera of the IRG rate) / (mean over genera of the comparator rate).
  The rate is the share with a known defense gene within ±10. It uses primary genera that have at
  least one IRG locus and at least one comparator.
- *Test:* 10,000 permutations that shuffle the IRG/comparator labels within each genus.
- *Verdicts:*
  - **IRG-specific** if R_gtp ≥ 1.5 and p < 0.05.
  - **Shared with rare GTPases** if R_gtp ≤ 1.2.
  - **Inconclusive** otherwise.
- *Reported with it:* the comparator rate next to the Stage 1 matched rate (9.3%), and dynamin-like
  comparators (Dynamin_N) on their own.

**T3, distance profile (descriptive).**
- *Bins:* offsets of 1–3, 4–6 and 7–10 genes on either side.
- *Measure:* per bin, the genus-averaged share with a known defense gene in that bin, for IRGs and
  for their matched genes, plus the ratio between them.
- *Reading fixed now:* "tight" if the 1–3 ratio is at least 2× the 7–10 ratio (points to a working
  unit with a neighbour). Otherwise "island-level" (IRGs are in defense-rich stretches, not tied to
  one neighbour).

**T4, robustness of Bar 1.** Bar 1 is recomputed under each variant:
- (a) DefenseFinder calls only;
- (b) PADLOC calls only;
- (c) no restriction–modification systems in the outcome (any DefenseFinder type or PADLOC system
  whose name contains "RM");
- (d) no Type I restriction–modification in the outcome;
- (e) only loci with all 20 neighbours available;
- (f) leave one phylum out, reporting the lowest R (1,000 permutations each);
- (g) a ±5-gene neighbourhood.

Verdicts:
- **Robust** if every variant has R ≥ 2.
- **Fragile** if any variant has R ≤ 1.5 (that variant is named).
- **Mostly robust** otherwise.

**Part 1 reading.**
- *"Robust defense-island association":* T1 passes, T4 is robust or mostly robust, and T1b is not
  "explained".
- *"Explained by variable regions":* T1 says explained.
- *Otherwise:* each result is reported as it stands.
- *T2:* decides whether the claim is about IRGs or about rare GTPases in general.

## Part 2: how strong? A guilt-by-association scale

**T5.** The method that found many anti-phage systems ranks gene families by how often they sit in
defense islands. Here we place IRGs on that scale within the same 217 genomes.
- *Family score D(F),* for each global family F with members in at least 10 genera:
  - per member, look for a known defense gene within ±10;
  - ignore neighbours in F itself, and neighbours in the same defense-system call as the member;
  - D(F) is the mean over genera of the share of members that have one.
- *IRG score:* the 226 IRG loci are scored as one pseudo-family in the same way.
- *Comparison sets:*
  - **accessory non-defense families:** under 5% of members are known defense genes, and the median
    member prevalence (species fraction in its genus, among genera with at least 5
    representatives) is at most 0.5;
  - **all non-defense families**, as a secondary set.
- *Reference:* the median D of defense families (at least 50% of members are known defense genes).
- *Verdicts* against accessory non-defense families:
  - **Top-tier** if the IRG score is above their 99th percentile;
  - **Notable** if above the 95th;
  - **Ordinary** otherwise.
- *Reported with it:* the 20 highest-scoring non-defense families, with Pfam names. This is
  descriptive, a list of other candidates.

## Part 3: why? (descriptive, plus one test)

- **T6a.** P-loop motif class of IRGs and of the short partner (GxxxxGK[ST] vs others such as GMS).
  Animal IRGs split into GKS effectors and GMS regulators.
- **T6b.** Pfam domain architecture of IRGs and partners (every Pfam domain at the gathering cutoff).
- **T6c.** Recurrent neighbour families within ±5 genes of IRGs (in at least 5 genera), with Pfam
  names and defense status, compared with matched-gene neighbourhoods.
- **T6d.** A hydrophobic segment after the G domain. This is a proxy for membrane anchoring: any
  19-residue window with a Kyte–Doolittle mean of at least 1.6, after the end of the IIGP match.
  It is compared between IRGs with and without a defense neighbour, and for partners. The Eleos
  preprint uses Phobius, TMHMM and DeepTMHMM; ours is a proxy and is labelled so.
- **T6e, phylogeny (one test).**
  - *Tree:* FastTree (LG) on a MAFFT alignment of the GTPase domains of the 226 IRGs, the 35
    partners, animal IRGs (mouse Irga6, Irgb6, Irgm1; human IRGM, IRGC), human GIMAP5, the Eleos
    proteins found in the 217 genomes, and dynamin-like proteins from the same genomes.
  - *Description:* where bacterial IRGs sit relative to animal IRGs and to Eleos.
  - *Test:* on the bacterial-IRG subtree, parsimony steps of "defense neighbour yes/no" against
    1,000 random relabellings of the tips. **Clade-associated** if p < 0.05.

## Part 4: importance (descriptive)

- Prevalence: IRG hits among GTDB r232 bacterial species representatives, and phyla covered.
- Placement against the literature: Eleos/GIMAP (Cury et al. 2024; the 2026 preprint), DynA, and
  other immune genes of bacterial origin.

## Not run without the user's approval

DefensePredictor (Laub lab, Science 2026; public code). It scores proteins as defensive from
protein-language-model embeddings. It needs whole-genome input and recommends a GPU. 2.5 of the 32
approved GPU-hours remain.
