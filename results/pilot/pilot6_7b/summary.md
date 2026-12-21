# Week-1 pilot result (2026-12-21)

**Decision rule (plan + predictions file): both gates pass, so GO to week 2.**

Model evo2_7b, bf16, one H100 (Chimera). 6 pilot genomes, 6 IRGs + 16 housekeeping GTPases
(22 genes), 17,412 variants. Cost 3.06 GPU-h for the pilot (2.51 + 0.55) plus 0.64 GPU-h install check.
Throughput 26,000 nt/s at 8,192-nt windows, batch 8.

## Install check
BRCA1 notebook reproduced: evo2_1b_base AUROC 0.732 (notebook: 0.73). evo2_7b on the same
variants: 0.877.

## Gates
| Gate | Rule | Result |
|---|---|---|
| P1 stop < missense < silent | ≥ 90% of genes | 22/22 genes (100%): PASS |
| P2 housekeeping P-loop K ≥ 90th pct (genus median) | ≥ 80% of genera | 5/5 genera (97.1–100): PASS |

## Descriptive (pilot n = 5 genera; no pass/fail claimed)
- P3: IRG P-loop K82 98–100th percentile, G3 D126 95–100, G3 G129 98–100 in all six IRGs.
- Residue 106 percentile: 72, 82 (Flavobacterium, Glu), 51, 72 (Caldimonas, Azohydromonas, Asp),
  69 (Lignipirellula, Glu), 8.5 (Vibrio, Glu).
- P5 (Glu↔Asp swap at 106 cheaper than →Ala/→Gln): yes in 4/6 genes (both Asp type and both
  Flavobacterium, where the swap is the cheapest or second-cheapest of 19 changes); no in
  Lignipirellula and Vibrio, where →Ala or →Gln scores at or above the native residue (106 looks
  unconstrained there).
- P6 (residue 159 > 50th pct): 19.5, 83.5, 46, 27, 97, 94.5 → 3/5 genera.

## Checks
- Strand averaging: forward-only vs averaged variant scores, Spearman 0.96 (rule ≥ 0.8).
- Fast pass vs full pass: codon certainty vs mean missense cost, Spearman 0.83.
- Own log-probs = score_sequences exactly (max |diff| 0).

## Caveats found
1. Housekeeping genes look memorized: mean certainty 0.75–0.98 (0.95–0.98 in Flavobacterium)
   vs 0.45–0.48 for every IRG. Mean missense cost in IRGs is about half that in housekeeping genes.
   Within-gene percentiles partly absorb this, but between-family comparisons (P4) need the
   held-out-genome check.
2. Codon certainty is biased against Ser, Arg, Leu (two unrelated codon families, so the first
   base stays uncertain when the amino acid is fixed): housekeeping P-loop Ser at 9–34th pct;
   R159 percentiles scatter.
3. Single-residue percentiles are noisy across relatives: the two Flavobacterium IRGs (86.5%
   protein identity, same GAA codon at 106) give 72 vs 82 at 106 and 19.5 vs 83.5 at 159.
4. Exploratory: all six IRGs share a high-certainty peak near Irga6 ~295–300 (helical domain).

## Files
`pilot_readout.json`, `certainty.npz`, `irg_certainty_along_protein.png`, `variant_scores.tsv`
(per part: `../pilot5_7b`, `../vpara_7b`).
