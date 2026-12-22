# Close-relatives check (A9b), 2026-12-22

MMseqs2 easy-cluster, 60% identity, 80% coverage, per role; cluster representatives only.
IRG 226 → 71; housekeeping 597 → 128; YchF-excluded controls 191 → 60; A2 controls 225 → 41.

| Planned result | All genes | 60% representatives | Holds? |
|---|---|---|---|
| P1 | 256/256 genes | 80/80 genes | yes |
| P2 | 116/116 genera | 75/75 genera | yes |
| P3 | 105/105 genera | 63/63 genera | yes |
| P4 (fail, opposite) | IRG 65th vs control 91st percentile | IRG 64th vs control 93rd (A2: 95th) | yes (still fails) |
| P4 held-out | 66th vs 91st | 58th vs 93rd | yes (still fails) |
| P5 | Glu 86%, Asp 95% of genera positive | Glu 85%, Asp 94% | yes |
| P6 | 72% of genera (rule ≥ 70%) | 65% of 63 genera | **no: pass → fail** |
| E3a | tolerated, z +1.09 | tolerated, z +1.04 | yes |
| E3b | as tolerant as other loops, +0.34 | +0.34 | yes |

Rule (plan): all planned results hold. They do except P6, whose narrow pass does not survive removing
close relatives; P6 should be reported as not robust.

Files: keep_noYchF.txt, keep_A2.txt (kept gene names); readouts in results/full/merged/readout_cr60_*.json
and results/exp3/merged/readout_cr60.json.
