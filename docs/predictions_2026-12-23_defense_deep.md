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

## Results (added 2026-12-23, after the readout)

**Runs** (results/defense3/stdout.txt, readout.json, tree_readout.json):
- Chimera job 4338669: Pfam 39.0 (53,275 families), HMMER 3.4, MMseqs2 20.ae60e.
- Selected profiles: 150 mobile-element and 66 GTPase profiles.
- Marked genes: 9,244 mobile-element marker genes and 5,369 GTPase-domain genes among 916,312.
- Global families: 263,365.
- Re-deriving Stage 1 Bar 1 gives R = 2.87, as recorded.

| Test | Result | Verdict |
|---|---|---|
| T1, island-matched | 26.0% vs 11.0%, R = 2.37, p = 1 × 10⁻⁴; 165 loci, 66 genera; accessory share 0.485 (IRG) vs 0.486 (matched) | **PASS** |
| T1b, also matched on mobile elements | 23.6% vs 10.9%, R = 2.15, p = 0.001; 146 loci, 62 genera | **PASS** |
| T2, rare GTPases | IRG 14.7% vs rare GTPases 7.8% (1,199 genes, 46 genera), R_gtp = 1.88, p = 0.031 | **IRG-SPECIFIC** |
| T3, distance | IRG/matched ratio 3.3 (1–3 genes), 2.7 (4–6), 2.3 (7–10) | **island-level** |
| T4, robustness | R from 2.12 to 3.19 across variants (below) | **ROBUST** |
| T5, guilt-by-association scale | IRG D = 0.231; accessory non-defense 95th percentile 0.228, 99th 0.520; rank 37 of 740 | **NOTABLE** |
| T6e, tree | defense neighbour: 29 parsimony steps vs null median 34, p = 0.003 | **CLADE-ASSOCIATED** |

**Part 1 reading: robust defense-island association, specific to IRGs among rare GTPases.**

**T1 and T1b, context.**
- *Mobile elements:* a mobile-element marker lies within 10 genes of 25% of IRGs, against 14% of the
  Stage 1 matched genes. Matching on it (T1b) still leaves R = 2.15.
- *Drops:* T1 dropped 17 loci with fewer than 3 candidates; T1b dropped 36.

**T2, context.**
- *Comparator rate:* 7.8%, below the Stage 1 matched-gene rate (9.3%). Rare GTPases as a class are not
  defense-linked.
- *Rare dynamin-like proteins:* the exception, at 20.9% (43 genes, 18 genera). This fits the known
  dynamin-like defense proteins (DynA, Eleos).
- *Comparators near IRGs:* 14 comparators lie within 10 genes of an IRG. The rule did not exclude them.
- *p-value:* 0.031 is a modest margin.

**T4, variants.**

| Variant | R | p |
|---|---|---|
| (a) DefenseFinder only | 2.86 | 1 × 10⁻⁴ |
| (b) PADLOC only | 3.19 | 1 × 10⁻⁴ |
| (c) no restriction–modification | 3.10 | 1 × 10⁻⁴ |
| (d) no Type I restriction–modification | 2.77 | 1 × 10⁻⁴ |
| (e) all 20 neighbours | 2.47 | 4 × 10⁻⁴ |
| (f) leave one phylum out, lowest (Pseudomonadota) | 2.12 | 0.002 |
| (g) ±5 genes | 3.09 | 2 × 10⁻⁴ |

The literal "RM" rule in (c) also removes DISARM, which carries a DNA methylase.

**T5, context.**
- *IRGs against known defense genes:* the median D of 67 defense families is 0.25. So IRGs sit near
  other defense systems about as often as known defense genes do.
- *Partner family:* the family ranked 16th above the IRGs (MMR_HSR1, D = 0.39) is the IRG partner
  (22 of its 25 members). It is not independent. Without it, IRGs rank 36th of 739.
- *The 35 families above the IRGs* are mostly known defense-island residents:
  - *genes recently tied to defense but not in our catalogs:* prokaryotic Schlafen, SNF2-type
    helicases, YeeC nucleases, Fic, RhuM;
  - *toxin–antitoxin genes:* HicA, HepT-like, HipA, PIN, Gp49;
  - *integrases and transposases.*

  The list with Pfam names is in results/defense3/T5_highD.domtbl and T5_families.tsv.

**Part 3, why (descriptive).**
- *T6a:* all IRGs (225 of 226; one has no match) and all 35 partners carry a canonical GKS P-loop. There is
  no GMS-type regulator, so the animal GKS/GMS split has no bacterial counterpart here.
- *T6b:* every IRG is one IIGP domain covering most of the protein (median match end at residue 316),
  with no domain after it. The other Pfam hits (MMR_HSR1, FeoB_N, ABC_tran, Dynamin_N) overlap the same
  GTPase region. There is no fused nuclease, TIR or other effector domain. Partners are a single
  MMR_HSR1-type GTPase.
- *T6c:* the only neighbour families within ±5 genes of IRGs in at least 5 genera are the two partner
  families (15 and 7 genera; absent near matched genes). There is no other recurring cassette.
- *T6d (proxy):* a hydrophobic segment after the G domain is found in 4 of 36 IRGs with a defense
  neighbour and 16 of 190 without (Fisher p = 0.53).
- *T6e, tree* (372 G domains, FastTree LG, rooted on human GIMAP5):
  - the animal IRGs form a clade (support 1.0);
  - they sit inside the bacterial IRG clade, sister (support 0.88) to 13 Glu-type IRGs from
    Bdellovibrionota_B (RFOM01, JAYTOT01, JADCJN01), none of which has a defense neighbour;
  - Eleos proteins and 99 of 100 dynamin-like proteins fall outside the IRG clade;
  - the partners form one clade (support 0.999) inside it;
  - Asp- and Glu-type IRGs split cleanly (4 parsimony steps).
- *Deviations in T6e:* 100 of 149 dynamin-like proteins were drawn at random (seed 20261223) to keep
  the tree readable. Proteins with no GTPase-domain hit (some Eleos genes, 1 partner) were left out.
  The tree uses one domain and FastTree's local support. Treat its shape as a lead, not a result.

**Part 4, importance (descriptive).** Bacterial IRGs are found in 245 of 189,801 GTDB r232
bacterial species (0.13%), in 119 genera across 16 phyla. They are rare but scattered across distant
lineages.

**Reading.**
- *Is it real?* Every computational check passes:
  - the defense enrichment survives matching on rarity, on how variable the neighbourhood is, and on
    nearby mobile elements;
  - it holds with either tool alone, without restriction–modification, and with any phylum removed;
  - it is specific to IRGs among rare GTPases, though rare dynamin-like proteins show a similar rate;
  - it is carried by particular IRG lineages (the Asp-type ones).
- *Why?* IRGs behave like stand-alone residents of defense islands, not like a part of one known system.
  - The enrichment is spread over ±10 genes, and the only recurring neighbour is their own short
    paralog.
  - The protein is a bare GTPase with no fused effector. If it defends, the GTPase itself does the
    work, as in DynA, Eleos and animal IRGs, all of which act on membranes.
  - The tandem pair of related GTPases echoes Eleos and the tandem arrays the 2026 preprint links to
    immunity.
- *How strong?* IRGs sit near other defense systems about as often as known defense genes do. That
  puts them in the top 5% of uncharacterized accessory families, alongside other defense-island
  residents. It is a solid candidate, not an outlier.
- *What remains:* computation cannot show function. The next steps need a GPU, so the user's approval:
  DefensePredictor, and structure prediction of the IRG–partner pair. A phage-challenge experiment is
  the real test.
