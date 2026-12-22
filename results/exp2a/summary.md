# Experiment 2a readout: defense and mobile neighborhoods (run and read 2026-12-22)

No GPU. 217 genomes, 105 genera; 1,206 windows (226 IRG, 214 housekeeping, 651 random, 115 related-GTPase
loci). Tools: DefenseFinder 3.0.0 (models 3.1.0), PADLOC 2.0.0, geNomad 1.13.0 (database 1.9); pyrodigal 3.7.1
gene calls. Rules: docs/predictions_2026-12-22_exp2a.md (A9a).

| Test | IRG loci | Random loci | p (one-sided) | Holm p | Pre-registered verdict |
|---|---|---|---|---|---|
| 2a-D defense fraction of neighbours | 4.2% | 1.0% | 0.0005 | 0.002 | negative (median genus difference = 0) |
| 2a-M mobile fraction of neighbours | 11.4% | 3.7% | 0.011 | 0.044 | negative |

The rule needed Holm p < 0.01 **and** a median genus difference above 0. The rank test passes for defense,
but most genera have no defense gene near either kind of locus (48 of 105 tie at zero; 33 favour IRGs, 24
favour random), so the median difference is 0 and the verdict as written is negative. The median condition
fits a sparse measure poorly; this is stated, not changed after the fact.

Descriptive (no pass rule): loci with at least one defense gene among their 20 neighbours: IRG 18%, related
GTPase 10%, random 9%, housekeeping 4%. With a prophage/plasmid mark: IRG 7%, related GTPase 3%, random 3%,
housekeeping 0%. IRG vs housekeeping: defense p = 3e-6, mobile p = 2e-4.

Exploratory: the defense excess comes from Asp-type IRGs (p = 0.0007, 63 genera), not Glu-type (p = 0.12, 42
genera); the plan's "positive in the Glu type only" outcome is not seen. Related-GTPase loci are not enriched
(0.5% vs 0.8%). Adding PADLOC DMS_other changes nothing (p = 0.0005). Systems next to IRGs: mostly
restriction–modification (type I most often), then McrBC, Gabija, Septu, viperin, AbiL, BREX and PADLOC
candidate systems. Strongest IRG neighbourhoods: Acidocella (83% of neighbours in systems: RM type I, SoFic),
Deinococcus (BREX, McrBC, on a window geNomad calls mobile), Nitrospira_E (Avs, RM I), Falsibacillus (Gabija,
Menshen).

Positive control: DefenseFinder finds a system in 50% of genera across all windows (rule ≥ 30%): pass.

Caveats: IRG contigs are short more often than random ones (34% vs 18% under 40 kb), which can raise geNomad
plasmid calls. DefenseFinder's online model-version check hit GitHub's hourly limit after 403 windows; the
rest ran with the check skipped, using the same models installed that morning.

Files: readout_exp2a.json, exp2a_loci_scores.tsv, loci.tsv, versions.txt, exp2a_figure.png.
