# Experiment 3 readout: insertion swap (scored and read 2026-12-21/22)

evo2_7b; 17,542 edits; 3.9 GPU-h (2 shards). Rules: docs/predictions_2026-12-22_exp3.md (A8).

| Test | Result | Verdict |
|---|---|---|
| E3a (planned) | 11 animal insertions vs 20 random at the site: median over 105 genera z = +1.09; no genus ≤ −2; Holm p = 1.0 | TOLERATED |
| E3b (planned) | random insertions, site vs 5 other loops: median z = +0.34; Holm p = 1.0 | SITE AS TOLERANT AS OTHER LOOPS |
| E3a held-out | genomes absent from r220: z = +0.97 (52 genera) | same direction |
| E3c (exploratory) | consensus z at the site: IRGs +1.97 vs controls +0.96 (62 genera), p = 1.6e-11 | IRGs accept it better |
| E3d (descriptive) | site deletion costlier than every loop deletion in 4/10 animal IRGs | IN BETWEEN |

Per insertion (median z over genera): consensus LKDED +1.97; animal +0.34 (lancelet LKPKA) to +1.65
(python LGDEE); non-animal −0.34 (Symbiodinium LKPRS) to +1.75 (Prorocentrum LNDDD).

Reading (plan): tolerated and not tightly constrained → nothing suggests selection would remove the
insertion in bacteria; the conjecture's ancestry argument stands. Caution: scoring above random likely
reflects composition (animal insertions are acidic, like the residues next to the site in bacteria),
not a preference for the insertion. The test says nothing about the ancestor or direction of transfer.

Files: readout_exp3.json, exp3_figure.png, exp3_scores.tsv.
