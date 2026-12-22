# Ranked IRG loci and wet-lab shortlist (built 2026-12-22)

Rules: docs/deliverables_2026-12-22_ranking.md (A10), committed before the table was built. No GPU.
Inputs: Experiment 2a tool outputs (recomputed per-locus scores match exp2a_loci_scores.tsv exactly),
the V. parahaemolyticus CDC_K4557 IRG window run the same way (results/exp2a_vpara; same tool versions),
GTDB r232 metadata and NCBI Datasets genome reports (data/hosts).

- 227 IRG loci ranked (226 from 2a plus V. parahaemolyticus). Full table: ranked_irg_loci.tsv.
- 41 of the 226 scored loci have at least one defense gene among their 20 neighbours.
- Lab status of the 226 scored loci: 62 in strains that can be ordered, 28 isolated but not in a public
  collection, 136 never grown (metagenome-assembled).
- 11 loci in 10 genera pass shortlist rules 1–3 (defense gene nearby, orderable, complete gene).
- The four strongest neighbourhoods (ranks 1–4: Acidocella KAb 2-4, Deinococcus QL22, a Nitrospira_E
  MAG, Syntrophopropionicum C1) are in hosts with no public strain.

## Shortlist (A10b)

| Rank | Host (strain) | Collection numbers | IRG type | Defense systems among neighbours | Share of neighbours in a system |
|---|---|---|---|---|---|
| 5 | Falsibacillus albus GY 10110 | CGMCC 1.13648, NBRC 113502 | Asp | Gabija + Menshen (one locus) | 25% |
| 8 | Massilia (GTDB Telluria) pinisoli T33 | JCM 31316, KACC 18748 | Asp | Prometheus, RM type IIG, TagI, PDC-S37 | 18% (17 neighbours) |
| 9 | Deinococcus rhizophilus MIMF12 | CGMCC 1.61579, KCTC 43572 | Asp | Druantia (partial) | 17% (12 neighbours); window called plasmid/virus |
| 22 | Desulfonema limicola 5ac10 | DSM 2076, ATCC 33961 | Asp | PADLOC candidates only (PDC-S03, PDC-S32) | 10% |
| 25 | Lottiidibacillus patelloidae SA5d-4 | MCCC 1A11654, KCTC 33831 (species description) | Asp | McrBC | 10% |
| 23 | Vibrio parahaemolyticus CDC_K4557 (plan's named candidate) | none found (CDC strain) | Glu | Type IV restriction, VP1839 | 10% |

Collection numbers are from NCBI Taxonomy type-material names (looked up after the shortlist was fixed).
All five rule-selected loci are Asp type. Outside the rule, the best orderable Glu-type loci are
Polaribacter bernardetii PVT-9a (rank 28, Nemetona) and Flavobacterium bizetiae CIP 105534 (rank 29,
PADLOC candidate PDC-S05).
