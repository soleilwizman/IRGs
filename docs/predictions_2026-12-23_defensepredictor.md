# DefensePredictor on the IRG genomes (amendment A17)

Written 2026-12-23. The user approved the GPU use ("Run DefensePredictor now", 2026-12-23), within the
2.5 GPU-hours left of the approved 32. No score has been computed yet.

**What DefensePredictor is.**
- A published model (DeWeirdt, Mahoney & Laub, Science 2026; package `defense_predictor` 1.1.2,
  weights from Zenodo record 17258204).
- It gives each protein a log-odds of being an anti-phage defense protein.
- Its features cover the gene and its 2 nearest neighbours on each side: ESM2-150M embeddings,
  nucleotide composition, length, orientation and spacing. It does not look further than ±2 genes.
- IRGs are not part of any known defense system, so they cannot have been positives in its training.
- The authors recommend a log-odds cutoff of 4 for calling a protein defensive.

**Run.**
- *Genes:* the same 217 genomes and pyrodigal gene calls as Stage 1. Each genome becomes a GFF3 with
  its NCBI assembly embedded, and locus_tag is set to the Stage 1 gene id.
- *Step 1, CPU:* the package's own GFF reader writes the protein files.
- *Step 2, GPU:* the package's own ESM2 function makes the embeddings. One GPU, a hard time limit of
  2 hours.
- *Step 3, CPU:* the package's predictor runs on each genome, given those embeddings.
- *Nothing else is changed.*

## Readability check (must pass before any IRG result is read)

Known defense genes (Stage 1 primary definition) against all other genes of the 217 genomes.
- *Measure:* AUROC of the log-odds.
- *Readable* if AUROC ≥ 0.80.
- *Otherwise* the run is reported as failed and no IRG verdict is given.

Also reported: the share of known defense genes and of housekeeping genes (the 2a set) at log-odds ≥ 4.

## Primary test: IRGs whose ±2 window has no known defense gene

This keeps the test apart from the neighbourhood finding. The model's window then holds no known
defense gene, so a high score must come from the IRG itself or its non-defense neighbours.
- *Loci:* Stage 1 Bar 1 loci (178 loci, 70 genera, matched genes from results/defense2/matched.tsv).
  Keep loci whose IRG has no known defense gene within ±2 genes. Within each kept locus, keep the
  matched genes with no known defense gene within ±2. A locus left with no matched gene is dropped.
- *Called:* log-odds ≥ 4.
- *Statistic:* R_dp = (mean over genera of the share of IRGs called) / (mean over genera of the share
  of matched genes called).
- *Test:* 10,000 within-locus permutations, as in Bar 1.
- *Verdicts:*
  - **Pass** if R_dp ≥ 2 and p < 0.01. Also called **strong** if, in addition, at least 25% of IRG
    loci are called (genus-averaged).
  - **Negative** if R_dp ≤ 1.5: DefensePredictor does not single IRGs out.
  - **Inconclusive** otherwise.
- *If no matched gene is ever called* (R_dp infinite), the verdict follows the IRG share and p alone.

## Reported with it (descriptive)

- The mean log-odds of IRGs and matched genes under the primary filter, and the paired difference.
- All loci, without the ±2 filter.
- IRG scores split by Asp-type and Glu-type, and by whether a known defense gene lies within ±10
  (does the score follow the neighbourhood?).
- The short partner's scores.
- Rare GTPases (the A16 T2 comparators): the share called.
- The distribution of IRG log-odds (quartiles), and the share at log-odds ≥ 0 and ≥ 4.

## Note added before any score was computed (2026-12-23)

The model's training set (Zenodo 24450382, `model_seq_info.pq`) has 200,458 proteins, 14,623 of them
labelled defensive. It was searched with the Pfam IIGP profile (Pfam 39.0):
- *IRGs:* no training protein reaches the IRG threshold of 60 bits. IRGs are new to the model.
- *Weak hits:* 9 proteins score 20–31 bits. Eight are labelled defensive and all eight are Eleos
  proteins (LeoA, LeoBC); the ninth is a TIR protein labelled non-defensive.

So a high IRG score may partly mean "resembles the Eleos GTPases the model learned as defensive".
A16 showed that IRGs resemble Eleos only at a generic GTPase level. The planned rare-GTPase
comparison (descriptive) is the check: if rare GTPases, dynamin-like ones in particular, also score
high, the IRG score says little on its own. The rules above are unchanged.

---

# Results (2026-12-23)

**Runs.**
- All 916,312 genes in the 217 genomes were scored.
- GPU embedding took about 1.5 h on one H100 (job 4338751), and the CPU predict step finished.
- *Disclosure:* while testing the pipeline on one genome I saw one IRG score. NVXG01000049.1_12 (*Robiginitomaculum_B*) scored −3.38, not called. No other IRG score was seen before this readout.

**Readability: passes.**
- AUROC is 0.951 for 7,317 known defense genes against 908,995 other genes.
- At log-odds ≥ 4 the model calls:
  - 57% of known defense genes;
  - 0.5% of other genes;
  - 0 of 214 housekeeping genes.

**Primary test: Negative.**

| | Loci | IRGs called (≥ 4) | Matched genes called | R_dp | p | Verdict |
|---|---|---|---|---|---|---|
| No known defense gene within ±2 | 165 in 61 genera | 0% | 4.8% (of 3,073) | 0 | 1.0 | **Negative** |
| All loci (no filter) | 178 in 70 genera | 0% | 5.5% | 0 | 1.0 | — |

- 13 loci were dropped because the IRG has a known defense gene within ±2.

**Descriptive.**
- *No IRG is called anywhere:*
  - IRG log-odds for all 226: quartiles −6.7, −5.3 and −3.6; maximum 0.72.
  - 0.4% of IRGs reach 0, and none reach 4.
- *But IRGs score higher than their matched genes:* mean −4.5 against −10.2 under the primary filter. The paired, genus-averaged difference is +5.7 log-odds units.
- *By type:* Glu-type IRGs score a little higher than Asp-type (median −4.6 against −6.1). Neither has a call.
- *The score follows the neighbourhood a little:*
  - IRGs with a known defense gene within ±10: median −3.7;
  - IRGs without one: median −5.7;
  - no calls in either group.
- *Short partner:* median −6.8, none called.
- *Comparators:*

| Gene set | Median log-odds | Share called (≥ 4) |
|---|---|---|
| Eleos genes in these genomes (17) | 5.2 | 65% |
| Rare dynamin-like GTPases (43) | 1.8 | 30% |
| All rare GTPases (1,199) | −13.0 | 1.5% |

**Reading.**
- DefensePredictor learned Eleos as defensive, and it scores Eleos and many dynamin-like proteins as defense. It does not do so for bacterial IRGs.
- The IRGs sit in between:
  - well above ordinary rare genes and rare GTPases;
  - well below anything the model calls.
- So the model gives no independent support for "bacterial IRGs are defense genes". At most it says they look somewhat more defense-like than a typical gene of the same rarity. Part of that may come from their neighbourhoods, which the model also reads.
