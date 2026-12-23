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
