# Conservation baseline (amendment A13)

Written 2026-12-22. The user approved it ("ok", 2026-12-22). No conservation score has been computed
yet. No GPU is used. This is plan step 7, alignment half only; ESM-2 is not part of A13.

**Why.** The plan asks how much Evo 2 adds over a plain alignment: "If the two agree closely,
Experiment 1 confirms the conjecture's residue claims by a second method and adds little beyond that."

## Conservation score

**Alignment.**
- *IRGs:* data/align/full_irg.aln (226 bacterial IRGs; the Irga6 row is left out of the score).
- *Controls:* a MAFFT (--auto) alignment of each control family (MMseqs2 families from A11). Only
  families with at least 10 members are scored: F01–F06. A family of a few sequences gives no usable
  column statistics.

**Score per column.**
- *Weights.* Henikoff position-based sequence weights, so near-duplicate genes do not dominate.
- *Frequencies.* Weighted amino-acid frequencies over the 20 amino acids, with gaps left out.
- *Conservation* = (1 − H / ln 20) × (1 − weighted gap fraction), where H is the Shannon entropy.
- *Excluded columns.* A column with weighted gap fraction > 0.5 gets no score.

**Per gene.** Each residue takes its column's score. "Conservation percentile" is that residue's rank
among the gene's scored residues, computed with the same formula as the Evo 2 percentile in
analyze_full.py.

## Planned readouts

**B1. Per-residue agreement (the plan's question).**
- *Measure.* For each IRG, Spearman ρ between Evo 2 certainty and conservation over its scored
  residues. Reported: the median across genes (with IQR), and the median of genus medians.
- *Verdicts on the median of genus medians:*
  - ρ ≥ 0.6: "close agreement". Evo 2 largely restates the alignment.
  - 0.3 ≤ ρ < 0.6: "partial agreement".
  - ρ < 0.3: "weak agreement".

**B2. Key-residue claims with conservation in place of Evo 2.** These are the same tests, rules and
thresholds as the Evo 2 versions:
- *P3:* share of IRG genera whose genus median at K82, D126 and G129 is at or above the 90th
  conservation percentile. Evo 2: 105/105.
- *P4b:* IRG residue 106 against the controls' Thr + 4 (anchors from A12). Only anchored controls in
  F01–F06 are used. The test is a genus-pooled one-sided Mann–Whitney, PASS at p < 0.01, with at least
  30 control genera required. For a like-for-like comparison, the Evo 2 P4b is re-run on exactly the
  same controls.
- *P6 analogue:* share of IRG genera whose genus median conservation percentile at residue 159 is
  above 50. PASS at ≥ 70%. Evo 2's P6 used missense cost instead, so this is the nearest
  conservation equivalent, not the same measure.

**How B2 is read.** For each claim, either both methods give the same verdict (Evo 2 confirms the
alignment, adding nothing new on that claim) or they differ (I report which way).

**Not tested.** P5 (Glu↔Asp swap cheaper than Ala/Gln) has no conservation analogue beyond the
residue counts already known: 220 of 226 IRGs have Asp or Glu at 106.

**Limitation, stated in advance.** IRG conservation comes from one diverse alignment of 226 genes.
Control conservation comes from smaller, more uniform family alignments (EF-Tu members are often
more than 80% identical). Within-gene percentiles reduce this difference but do not remove it.

## Results (added 2026-12-22, after computing)

**B1. Per-residue agreement: partial.** Spearman ρ between Evo 2 certainty and conservation:
- median of genus medians 0.505 (105 genera);
- median per gene 0.514, IQR 0.47–0.55 (226 IRGs).

**B2. Key-residue claims: the alignment gives the same verdicts as Evo 2.**

| Claim | Conservation | Evo 2 |
|---|---|---|
| P3, GTP-binding motifs ≥ 90th percentile | PASS, 105/105 genera | PASS, 105/105 |
| P4b, 106 vs controls' Thr + 4 (same 132 controls, 50 genera, F01–F04 and F06) | PASS: IRG 82nd vs controls 31st, p = 2.9 × 10⁻⁵ | PASS: 66th vs 35th, p = 5.1 × 10⁻⁴ |
| Residue 159 above a typical residue | PASS, 100% of genera (conservation percentile) | PASS narrow, 72% (missense cost); 65% in the close-relatives check |

**Genus medians at the key residues (descriptive).**

| Residue | Evo 2 percentile | Conservation percentile |
|---|---|---|
| P-loop K82 | 99.7 | 97.0 |
| G3 D126 | 98.8 | 99.1 |
| G3 G129 | 99.2 | 99.1 |
| T102 column | 86.7 | 78.4 |
| 106 | 65.9 | 81.6 |
| 159 | 56.5 | 87.1 |

**Reading.** On every residue claim, the plain alignment reaches the same verdict as Evo 2. At
106 and 159 it gives the stronger signal. The plan's risk table covers this case: "Evo 2 matches
the alignment baseline in Experiment 1: a modest result; say so plainly and put the weight on
Experiment 2." Experiment 1 therefore confirms the conjecture's residue claims by a second
method. It adds little beyond the alignment.

Per residue, the two methods agree only partly (ρ ≈ 0.5). Without a ground truth, such as a
mutational scan, the remaining difference cannot be called signal or noise.

The P4b check without EF-Tu and CysN cannot be run on conservation: F03, F04 and F06 together hold
fewer than 30 genera.
