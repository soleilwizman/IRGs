# Preprint checks: held-out replication, phylogeny, structures (amendment A18)

Written 2026-12-23, after the user asked to "run all the things that have to get done in parallel in
silico". No tool has been run for any test below.
- *GPU:* only the structure step uses one, with a hard 40-minute limit. Together with DefensePredictor
  (A17) this stays inside the 32 approved GPU-hours.
- *Everything else is CPU.*

## H. Held-out replication (the 29 IRGs never used in any defense analysis)

**Why these 29.** A7 dropped 29 IRGs (28 genomes) only because their contigs are shorter than Evo 2's
8,192-nt window. No defense analysis has touched them, so they are an untouched test set. Their short
contigs give them few neighbours, so the test has little power.

**Method: Stage 1 unchanged, applied to these loci.**
- *Gene calls:* pyrodigal on the 28 genomes.
- *Defense calls:* DefenseFinder and PADLOC, same versions and models, same primary definition.
- *Families:* per-genus MMseqs2 families (30%/80%) built from the GTDB r232 species representatives of
  each genus.
  - The held-out genomes enter with their pyrodigal proteins, and their GTDB copies are left out.
  - Any of the 217 Stage 1 genomes in the same genus enters with its Stage 1 pyrodigal proteins.
- *Matched rare genes:* the same rules (prevalence, length, available neighbours ±2, not near an IRG,
  not defense, not in an IRG family), up to 20 per locus, seed 20261223 + locus.

**Test.**
- *Loci:* every held-out locus with at least 3 matched genes, whatever the genus size. There are too
  few loci to drop small genera.
- *Statistic:* Bar 1's R, with 10,000 within-locus permutations; p is one-sided.
- *Verdicts:*
  - **Replicates** if R ≥ 2 and p < 0.05.
  - **Consistent** if R > 1 but the first rule is not met.
  - **Does not replicate** if R ≤ 1.
- *Reported with it:* the number of loci with a known defense gene, the subset from genera with at
  least 5 representatives, and the loci dropped.

## P. Phylogeny with support and a placement test

**Sequences.**
- *Bacterial IRGs:* all 255 (226 scored plus the 29 held-out).
- *Short partners:* all 35.
- *Eukaryotic IRGs:*
  - UniProt entries in Eukaryota (taxonomy 2759) carrying Pfam PF05049, 300–700 residues;
  - clustered with MMseqs2 at 50% identity and 80% coverage;
  - cluster representatives kept, at most 80, drawn at random with seed 20261223 if there are more.
- *Other GTPase families (references and root):* UniProt Swiss-Prot entries with Pfam PF04548
  (GIMAP/AIG1), PF02263 (GBP, atlastin), PF00350 (dynamin, Mx, dynamin-like), PF00735 (septin),
  PF00009 (translation factors, the root) and PF01926 (MMR_HSR1, e.g. Era, EngA). Each is
  clustered at 50%, with at most 20 representatives per family (seed 20261223).
- *From the 217 genomes:* the Eleos proteins, and 30 bacterial dynamin-like proteins drawn at random
  (seed 20261223).

**Alignment and tree.**
- *Domain cropping:* each protein is cut to its best GTPase-domain match (A16 GTPase profiles,
  gathering cutoff).
- *Alignment:* MAFFT L-INS-i, trimmed with trimAl `-gappyout`.
- *Tree:* IQ-TREE 2 with ModelFinder (LG, WAG, JTT; +G4 or +R; ±F), 1,000 ultrafast bootstraps and
  1,000 SH-aLRT replicates.
- *Rooting:* on the translation factors.

**Questions and rules.**
- **P1.** Do all IRGs (bacterial and eukaryotic, partners allowed inside) form one group apart from the
  other families? *Supported* if UFBoot ≥ 95.
- **P2. Where do eukaryotic IRGs sit?**
  - *Comparison:* the ML tree against the best tree under the constraint "bacterial IRGs and
    partners form one group without eukaryotic IRGs".
  - *Test:* AU test (IQ-TREE, 10,000 RELL replicates).
  - **Nested** if the ML tree places eukaryotic IRGs inside the bacterial IRGs and the AU test rejects
    the constraint (p < 0.05).
  - **Sister** if the ML tree places them outside all bacterial IRGs.
  - **Unresolved** otherwise.
  - *Reported with it:* the bacterial group closest to eukaryotic IRGs and its UFBoot.
- **P3.** A16's defense-clade test repeated on this tree: parsimony steps of "defense neighbour" on the
  226 scored bacterial IRGs, against 1,000 relabellings. **Clade-associated** if p < 0.05.
- *Sensitivity (descriptive):* FastTree (LG+G) on the untrimmed alignment, for P2's direction only.

## S. Structures: are bacterial IRGs IRG-shaped?

**Predictions.**
- *Tool:* ESMFold (facebook/esmfold_v1, Hugging Face transformers).
- *Proteins:* the 255 bacterial IRGs, the 35 partners and the Eleos proteins.
- *Reference proteins, folded the same way:* mouse Irga6, Irgb6 and Irgm1; human IRGM, IRGC, GIMAP5,
  GBP1, MxA, dynamin-1, septin-2 and atlastin-1; *E. coli* Era, Der/EngA and EF-Tu; *B. subtilis* DynA.
  Sequences come from UniProt Swiss-Prot by gene name and organism.

**Comparison.** TM-align of each bacterial IRG against each reference, with the TM-score normalised by
the bacterial protein's length.

**Rule.**
- *Included:* bacterial IRGs with a mean pLDDT of at least 60. The number left out is reported.
- **Structurally IRG** if at least 80% of the included IRGs match an animal IRG best (mouse Irga6,
  Irgb6, Irgm1, human IRGM, IRGC) and their median best animal-IRG TM-score is at least 0.5.
- **Not IRG-specific** if fewer than 50% match an animal IRG best.
- **Mixed** otherwise.

**Reported with it.**
- The best-matching reference family for each partner.
- The partner's TM-score against its own IRG.
- The median TM-score to each reference family.
- Whether defense-linked IRGs differ from the rest (descriptive).

## Not run without the user's approval

Predicting the IRG–partner complex (AlphaFold-Multimer or AlphaFold 3) needs GPU time beyond the cap,
or a web service.

---

# Results (2026-12-23)

## H. Held-out replication: does not replicate (the test had little power)

**Runs.**
- 28 genomes; pyrodigal found all 29 held-out IRGs (100,561 genes).
- DefenseFinder and PADLOC finished on all 28 genomes: 876 primary defense genes, in 25 of the 28 genomes.
- Gene families were built for all 24 genera, 14 of them new to this project.

**Primary test** (28 loci in 23 genera; 1 locus dropped for having fewer than 3 matched genes):

| | IRG loci | Matched genes | R | p | Verdict |
|---|---|---|---|---|---|
| All loci | 0 of 28 with a defense gene | 1.6% | 0 | 1.0 | **Does not replicate** |
| Genera with ≥ 5 representatives | 0 of 18 | 1.3% | 0 | 1.0 | Does not replicate |

- No held-out IRG has a known defense gene anywhere on its contig, not only within 10 genes.

**How much power the test had** (descriptive, not pre-registered; `results/defense5/power.txt`).
- The held-out contigs are short:
  - median 4 neighbours available per IRG, against 20 in Stage 1;
  - 133 neighbours in total across the 29 loci.
- *Expected count if the link holds:* Stage 1 IRGs have a 1.0% chance per neighbouring gene of that gene being defense. At that rate the held-out loci would show about 1.3 hits. Seeing none would happen 26% of the time.
- *Expected count if there is no link:* at their matched genes' rate the loci would show 0.4 hits, and seeing none would happen 66% of the time.
- So the held-out data favour "no link" by a likelihood ratio of about 2.6. That is a mild blow, not a refutation. The held-out set cannot confirm the Stage 1 result.

**A bug found and fixed before this readout.**
- The first run of `defense5_analyze.py` used a ±2-gene window instead of Stage 1's ±10.
- I had misread "available neighbours within ±2" as the window. It is the matching tolerance.
- Rerun with ±10, as pre-registered. Neither the IRG count (0) nor the verdict changed.

**One detail settled while coding.** "Not in an IRG family" excludes families holding a held-out IRG or a Stage 1 IRG of the same genus.

## Amendment A18a to P (written before any corrected tree exists)

**1. Domain cropping fixed.**
- *The fault:* the A16 "GTPase" profile set was picked by keyword. Besides GTPase domains it holds GAPs, effector domains and accessory domains.
- *Effect:* 7 of the 516 reference proteins (all in the MMR_HSR1 group) were cut to a non-GTPase domain:
  - the KH-like domain of EngA (2);
  - TrmE_N (3);
  - GN3L_Grn1 (2).
- *Fix:* cropping now uses only the 19 P-loop GTPase (G) domain profiles: AIG1, Arf, DO-GTPase1/2, Dynamin_N, FeoB_N, GBP, GTP_EFTU, Gtr1_RagA, IIGP, MeaB, MMR_HSR1, Ras, RHD3_GTPase, Roc, RsgA_GTPase, Septin, SRP54, URGCP_GTPase.
- *What changed:* all 7 are now cut to MMR_HSR1 (19) or Ras (1). Every other protein is cut exactly as before. Bacterial and eukaryotic IRGs are all cut to IIGP.
- The faulty runs are discarded.

**2. What I saw from the discarded runs (disclosure).**
- *Main ML run:* only the chosen model (LG+R7). It was stopped at search iteration 6, and no topology was read.
- *Untrimmed FastTree (the sensitivity tree):*
  - One eukaryotic IRG (A0ABN7TE74, 538 aa, a TrEMBL entry) fell outside everything else, next to two of the mis-cut proteins.
  - The other 79 eukaryotic IRGs sat in a large clade that also held all bacterial IRGs and several other families.
- The fault came to light while I looked at that stray.

**3. Stray sequences.** One divergent sequence can sit outside its family and decide a strict monophyly call. P1 and P2 are therefore reported two ways:
- *Strict, as pre-registered:* uses every sequence. This stays the primary verdict.
- *Core, added here after seeing the stray:*
  - The eukaryotic IRG group is the smallest clade that holds at least 90% of the eukaryotic IRG sequences.
  - The bacterial IRG group is the smallest clade that holds at least 90% of the bacterial IRGs plus partners.
  - The P1 and P2 rules are applied to these groups, and every sequence left out is named.
- *Unchanged:* the AU test and its constraint (all sequences).

**4. Software and where things run.**
- IQ-TREE 3.1.4 replaces IQ-TREE 2: same model set, ultrafast bootstrap, SH-aLRT and AU test. The `+R` search allows up to 10 rate categories.
- ModelFinder runs first. The main tree and the constrained tree then run in parallel on Chimera CPUs, with the same model and seed.

## S. Structures: Structurally IRG

**Runs.**
- ESMFold (facebook/esmfold_v1, transformers 4.49, torch 2.5.1) folded all 322 proteins in one job: about 22 GPU-minutes, H100, job 4339013. These are the 255 bacterial IRGs, 35 partners, 17 Eleos proteins and 15 references.
- A first submission died after 18 s. Installing transformers had pulled in a PyTorch too new for the GPU driver; it was rebuilt pinned to torch 2.5.1.
- TM-align (version 20240303) was run locally.
- A parser bug was fixed before this readout: this TM-align version prints "Structure_1" where the parser expected "Chain_1", so the first pass returned no scores.

**Rule result.**
- All 255 bacterial IRGs pass the confidence filter: pLDDT minimum 70, median 90. None was left out.
- **255 of 255 (100%) match an animal IRG best:** human IRGC 243, mouse Irgb6 10, mouse Irga6 2.
- The median best animal-IRG TM-score is **0.853**.
- **Verdict: Structurally IRG.**

| Reference | Median TM-score (bacterial IRGs) |
|---|---|
| Human IRGC | 0.853 |
| Mouse Irgb6 | 0.817 |
| Mouse Irga6 | 0.802 |
| Mouse Irgm1 | 0.458 |
| Human IRGM (181 aa, truncated) | 0.359 |
| *B. subtilis* DynA | 0.414 |
| Septin-2, atlastin-1, Era, GIMAP5, Der, MxA, EF-Tu, GBP1, dynamin-1 | 0.375–0.403 |

- *The match is clean:*
  - every bacterial IRG scores at least 0.52 against IRGC, and 90% score at least 0.80;
  - the best non-IRG score for any bacterial IRG is 0.51, with a median of 0.42;
  - the median lead of the animal-IRG match over the best other family is 0.44.
- *What that means:* a TM-score near 0.4 is what two P-loop GTPases share through the G domain alone. A score near 0.85 means the same fold along the whole length, helical domains included.
- *Mouse Irgm1 scores low:* its predicted structure matches mouse Irga6 at only 0.46. Irgm1 belongs to the GMS subfamily, while all bacterial IRGs carry the GKS P-loop (A16); its prediction may also be off.

**Reported with it.**
- *Partners:*
  - best match is an animal IRG for 12 of 35 and *B. subtilis* DynA for 23;
  - median pLDDT 84;
  - median TM-score against their own IRG 0.64, normalised by the partner's length. Most of the partner fits onto the IRG.
- *Eleos proteins (a negative control):* best match bacterial dynamin for 11 of 17, dynamin/Mx for 5 and GBP for 1; animal IRG for none.
- *Defense-linked IRGs against the rest:* no difference. Both groups are 100% IRG-best, with medians of 0.849 and 0.855.

**Caveats.**
- Every structure here is a prediction, the references included.
- ESMFold works from a protein language model. Its predictions for proteins of the same Pfam family may agree partly because the model recognises the family, so this is not independent of sequence similarity.
- TM-scores are normalised by the bacterial protein's length. Longer references (IRGC, 463 aa) can score a little higher for that reason alone.
- Even so, the result is strong and specific. Bacterial IRGs are predicted with high confidence to have the full IRG architecture, not just a GTPase domain, and to be closer to animal IRGs than to GIMAPs, GBPs, dynamins or septins.

## P. Phylogeny: one IRG group; where animal IRGs sit is unresolved

**Runs (with A18a).**
- Sequences: 516 proteins cut to their G domain and aligned with MAFFT L-INS-i (1,223 columns). trimAl `-gappyout` keeps only **106 columns**: the families are distant and most columns are gappy, so the trimmed alignment carries little signal.
- IQ-TREE 3.1.4 on Chimera: ModelFinder chose LG+R7 (BIC). ML tree: UFBoot 1,000 and SH-aLRT 1,000; it ran past the default because UFBoot had not converged. Constrained tree run in parallel.
- Log-likelihoods: ML tree −58,595.2; constrained tree −58,614.5.
- *One fix:* the AU step first failed because IQ-TREE writes its own `PREFIX.trees` and so overwrote my input file of that name. It was rerun locally (same version, model and seed) with the input renamed.

**P1. Do all IRGs form one group?**
- *Strict: not monophyletic.* One eukaryotic IRG sits outside next to the root, so the smallest group holding every IRG is almost the whole tree (UFBoot 17).
- *Core reading (A18a):*
  - all 255 bacterial IRGs, all 34 partners and 78 of the 80 eukaryotic IRGs form one clade (UFBoot 85, SH-aLRT 84);
  - one non-IRG protein sits inside it: Q8W4I6, a 660-aa MMR_HSR1 protein;
  - outside it are 2 eukaryotic IRGs: A0A3Q2FCL7 (318 aa) and A0A409W6K7 (629 aa).
- So by the rule even the core reading is "not monophyletic", but only because of that one protein, and support is below 95 anyway.

**P2. Where do eukaryotic IRGs sit?**
- *AU test:* the best tree with bacterial IRGs and partners forced into one group is 19.2 log-likelihood units worse, p_AU = 0.38. **Not rejected.**
- *Strict:* **Unresolved.** The one stray eukaryotic IRG means "all eukaryotic IRGs" have no single position.
- *Core:* **Unresolved.**
  - The ML tree puts the eukaryotic IRG group inside the bacterial IRGs. Its closest bacterial group is 7 Glu-type IRGs from Bacteroidota: 6 *Flavobacterium*, 1 *Lacinutrix*, 1 of them defense-linked. The node joining them has UFBoot 97.
  - But the AU test does not reject the alternative, so the rule gives Unresolved.
- *Sensitivity, untrimmed FastTree (descriptive):* the eukaryotic IRG group is **sister** to all other bacterial IRGs (253 plus 34 partners; local support 0.99), not inside them.
- *Placement is unstable across methods.* A16's FastTree tree put eukaryotic IRGs next to Glu-type Bdellovibrionota_B IRGs. This ML tree puts them next to Glu-type *Flavobacterium* IRGs, and the untrimmed tree outside all bacterial IRGs. One consistent point: the nearest bacterial IRGs in the two "nested" trees are Glu-type.

**Two bacterial IRGs inside the eukaryotic IRG group (descriptive, both trees).**
- *Which:* both are held-out IRGs on short contigs:
  - JAHFEE01 sp. (Myxococcota, an environmental genome);
  - *Kistimonas scapharcae* (305 aa; the gene starts 8 nt into its contig, so it is probably cut short).
- *Identity:* each is closer to eukaryotic IRGs than to any bacterial IRG.
  - JAHFEE01: 37% to a bdelloid rotifer protein (*Adineta ricciae*, A0A815TGB9), against at most 34% to bacterial IRGs.
  - *Kistimonas*: 36% to a milkfish protein (A0A6J2URP7), against at most 31%.
- *Reading:* that is far from the near-identity expected from contamination by a sequenced organism. Possible explanations:
  - contamination by an unsequenced eukaryote in the sample;
  - transfer from eukaryotes back into bacteria.
- Short contigs cannot settle it. Neither is used in any defense test.

**P3. Defense status follows lineages: clade-associated.** On the 222 scored bacterial IRGs in this tree:
- 29 parsimony steps against a null median of 32;
- p = 0.037;
- weaker than in A16 (p = 0.003).

**Reading.**
- *Solid:* bacterial and eukaryotic IRGs belong to one family, apart from GIMAPs, GBPs, dynamins, septins and translation factors. That agrees with the structures (S).
- *Not settled:* whether animal IRGs arose from within bacterial IRGs (the conjecture's strong form) or are a sister lineage. The data here cannot decide it.
- A better test needs more alignable sites:
  - longer, IRG-only alignments;
  - structure-guided alignment;
  - an outgroup closer than translation factors.
