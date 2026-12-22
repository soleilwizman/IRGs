# Full Experiment 1 readout (scored 2026-12-21/22, read 2026-12-22)

evo2_7b, 8,192-nt windows, both strands; 1,171 genes, 125,285 variants, 21.9 GPU-h (4 shards).
Rules: docs/predictions_2026-12-21.md with amendments A1–A7. Primary control set: YchF-excluded (A6).

| # | Result | Verdict |
|---|---|---|
| P1 gate | stop < missense < silent in 256/256 genes (IRG and housekeeping) | PASS |
| P2 gate | housekeeping P-loop lysine ≥ 90th percentile in 116/116 genera | PASS |
| P3 | IRG K82/D126/G129 median ≥ 90th percentile in 105/105 genera | PASS |
| P4 | residue 106: IRG genus median 65th percentile vs aligned residue in controls 91st; one-sided p = 1.0 (A2 set: 65 vs 93, p = 1.0) | FAIL (opposite direction) |
| P4 held-out | IRGs from genomes absent from r220: 66th vs 91st | same (opposite) direction |
| P5 | Glu↔Asp swap cheaper than →Ala/→Gln: Glu type median > 0 (86% of 42 genera), Asp type > 0 (95% of 63) | PASS |
| P6 (A4) | missense cost at 159 above a typical residue in 72% of 105 genera (rule ≥ 70%) | PASS (narrow) |

Holm: P4 p = 1.0, so the correction changes nothing. Strand check: rank correlation 0.96 (rule ≥ 0.8).

Exploratory (not planned): controls' residue at the Irga6-106 column is mostly Asp (116/189; Gly 43,
Pro 15), median 90th–96th percentile by type. IRG 106: ≥ 90th percentile in 4% of genera, ≤ 50th in
24%; its missense cost exceeds a typical residue's in 80% of genera. Mean certainty: IRGs 0.45,
controls 0.80, housekeeping 0.72–0.81 (IRGs look less familiar to the model).

Files: readout_noYchF.json (primary), readout_A2.json, full_figure.png.
