# Accuracy audit of preprint_rev69.md (bacterial IRG-like GTPases at defense hotspots)

Sources: git repo /Users/soleilwizman/irg-evo2 (HEAD 8525676), results/, docs/predictions_*.md, scripts/, data/full_sets/irg.tsv, paper/figures/fig1-3.png. Numbers were recomputed from raw tables where possible (results/defense2/loci.tsv, results/defense6/tm_scores.tsv, data/full_sets/irg.tsv, data/gtdb/bac120_taxonomy_r232.tsv.gz, results/defense8/readout.json).

Overall: almost every number matches its source. No statistic or verdict is wrong in a way that changes a conclusion. The problems are mostly wording that claims more than the recorded verdict, one taxonomy error that reaches the abstract, one rounding error, and a few internal inconsistencies.

Counts: WRONG 1 · MISLEADING 12 (finding 3 is also an inconsistency) · INCONSISTENT 7 (finding 2 is wrong under GTDB taxonomy) · UNVERIFIABLE 4 (24 findings)

---

## Findings, most serious first

### 1. MISLEADING: "no preference" for CRISPR-Cas/RM, where the verdict is "not distinguished"
- **Where:** Abstract ("bacterial IRGs show no preference for CRISPR-Cas or restriction–modification partners"); the Results heading "No preference for CRISPR-Cas or restriction systems" and its sentence "They do not (Figure 2B)"; the Figure 2 title "…with no preference for CRISPR-Cas or restriction systems"; the Fig. 2B panel title "No preference for CRISPR or restriction"; Discussion ("they show no preference for CRISPR-Cas or restriction partners").
- **Draft says:** IRGs show no preference.
- **Source says:** the pre-registered verdict is **"Not distinguished"**. Q = 0.79 with a 95% interval of 0.31–1.61. The interval includes the rule's own "supports the proposed partners" threshold (Q ≥ 1.5), so a preference was not excluded. The Results paragraph itself says "the data neither show nor exclude a preference", which contradicts the heading and the abstract.
- **Evidence:** results/defense7/partner.json `primary.Q` = {Q 0.79, ci95 [0.305, 1.605], verdict "Not distinguished"}; docs/predictions_2026-12-23_function.md lines 97–100 (verdict rules) and 165.
- **Suggested fix:** "no detectable preference" or "not preferentially near…", in all five places.

### 2. INCONSISTENT (wrong under the paper's own taxonomy): "hosts from different classes (Gamma- and Betaproteobacteria)"
- **Where:** Abstract ("Closely related IRGs at different loci and in hosts from different classes point to horizontal transfer"); Results, "The gene moves between genomes" ("their hosts belong to different classes (Gamma- and Betaproteobacteria)").
- **Draft says:** *A. hydrophila* and *Comamonas acidovorans* are in different classes.
- **Source says:** the paper uses GTDB names throughout ("GTDB names" in the Fig. 1 caption, *Comamonas acidovorans*, *Sutcliffiella_A*, Bacillota and so on). In GTDB r232 both species are in **c__Gammaproteobacteria**, in different orders (o__Enterobacterales and o__Burkholderiales). "Betaproteobacteria" is NCBI taxonomy, where this species is *Delftia acidovorans*. The hotspot doc (line 225–226) carries the same NCBI-based wording, so the doc is also off.
- **Evidence:** data/gtdb/bac120_taxonomy_r232.tsv.gz: `…c__Gammaproteobacteria;o__Burkholderiales;f__Burkholderiaceae_C;g__Comamonas;s__Comamonas acidovorans` and `…c__Gammaproteobacteria;o__Enterobacterales;f__Aeromonadaceae;g__Aeromonas;s__Aeromonas hydrophila`; results/defense8/locus.json `irg_identity_all_pairs` (0.777).
- **Suggested fix:** "different orders (Enterobacterales and Burkholderiales)", or state that the class split is NCBI's.

### 3. MISLEADING / INCONSISTENT: the replication section says both replications "point the same way" and failed "for the same reason"
- **Where:** heading "Replication in new genomes points the same way but is underpowered"; the next sentence "Neither could settle the question, for the same reason: GTDB holds few IRG-carrying species beyond those already used."
- **Draft says:** both replications point the same way, and both were limited by GTDB species supply.
- **Source says:**
  - The held-out test gave R = 0 (0 of 28 loci, against 1.6% of matched genes). Its verdict is **"Does not replicate"**, and its likelihood ratio favours "no link" by 2.6. That is the opposite direction.
  - Its low power came from short contigs (median 4 neighbours), not from a lack of species. The draft's own next paragraph says this.
  - Only the new-species test (R 4.39) points the same way.
- **Evidence:** results/defense5/readout.json `primary` (R 0.0, verdict "DOES NOT REPLICATE", null_rate 0.0163); results/defense5/power.txt; docs/predictions_2026-12-23_preprint_checks.md lines 11–13 and 110–132.

### 4. MISLEADING (omission): the abstract and Discussion "Limits" leave out the failed held-out replication
- **Where:** Abstract (the caveat list ends "…and a replication in new species was underpowered"); Discussion, Limits ("Replication in new species was underpowered…").
- **Draft says:** the abstract lists limitations but names only the underpowered new-species replication.
- **Source says:** a second pre-registered replication (held-out IRGs) has the recorded verdict "Does not replicate". It had little power, but readers of the abstract and Limits are not told it exists.
- **Evidence:** results/defense5/readout.json; docs/predictions_2026-12-23_preprint_checks.md line 110 ("H. Held-out replication: does not replicate").

### 5. WRONG (rounding): lower bound of the interval for "other defense"
- **Where:** Results, "No preference…": "all other defense genes 3.3-fold (2.0–5.2)".
- **Draft says:** 2.0.
- **Source says:** the lower bound is 1.947, which rounds to **1.9** at one decimal. 2.0 comes from rounding twice (1.947 → 1.95 in the doc table → 2.0).
- **Evidence:** results/defense7/partner.json `primary.OTHER.ci95` = [1.947, 5.225].

### 6. MISLEADING: "bacterial IRGs, not Eleos, are the closest bacterial match to animal IRGs"
- **Where:** Discussion, Relation to prior work: "In predicted structure, bacterial IRGs, not Eleos, are the closest bacterial match to animal IRGs."
- **Draft says:** bacterial IRGs are the closest bacterial structural match to animal IRGs.
- **Source says:**
  - Only bacterial IRGs, their partners and 17 Eleos proteins were folded. Each was compared with 15 references. No other bacterial proteins were searched.
  - For Eleos only the best-matching family was recorded (bacterial dynamin 11, dynamin/Mx 5, GBP 1). Its TM-scores to animal IRGs are not reported, so "closest" is not a measured ranking.
  - The supported claim is narrower and already in the previous sentence: Eleos never best-matches an animal IRG.
- **Evidence:** results/defense6/struct_readout.json `eleos` (best_family only); scripts/defense6_struct_analyze.py line 70; docs/predictions_2026-12-23_preprint_checks.md lines 80, 208.

### 7. MISLEADING: "hotspots that IRG-lacking strains fill with other defense systems"
- **Where:** Discussion, paragraph 1 ("Within species, their insertion sites are hotspots that IRG-lacking strains fill with other defense systems"); also "What would settle it" ("*Acinetobacter baumannii* and *Aeromonas*, which carry IRGs at defense hotspots").
- **Draft says:** IRG-lacking strains fill the IRG spot with other defense systems, and *A. baumannii* carries its IRG at a defense hotspot.
- **Source says:**
  - At the IRG spot, d is 0.011–0.349 across the 9 species (median 0.13). Most IRG-lacking strains have no defense gene there.
  - In *A. baumannii* the spot is "almost always empty": d = 0.011, which is 3 of 274 genomes, and a = 0.073. The IRG rides in a McrBC/RM type II cassette, and 2 of those 3 IRG-lacking genomes carry McrBC, the same system found beside the IRG in carriers.
  - "Often fill" fits the data, and *Aeromonas* is the better-supported host example.
- **Evidence:** results/defense8/readout.json per-species `irg_spot_d`, `irg_spot_a`, `systems_at_irg_spot_in_irg_neg`, `shared_systems` (["DF:McrBC","PL:RM_type_II"]); docs/predictions_2026-12-23_hotspot.md lines 155–167.

### 8. MISLEADING (minor): the hotspot test is called "independent of the neighbour test"
- **Where:** Results, IRG insertion sites: "This test scores only genomes without an IRG, so it is independent of the neighbour test."
- **Source says:** the scored genomes do not overlap. But in *A. baumannii* the same McrBC/RM II cassette drives both signals: it is beside the IRG in carriers and at the spot in non-carriers. "Uses different genomes from" is accurate; "independent" overstates it.
- **Evidence:** results/defense8/readout.json `s__Acinetobacter baumannii.shared_systems`; docs/predictions_2026-12-23_hotspot.md lines 155–158.

### 9. INCONSISTENT: the date for when the catalogue results were committed, in Supplementary Table S1
- **Where:** Table S1, row "Catalogue rule and controls | 2026-12-21 (1919002, 855da37, b722976) | 2026-12-22".
- **Source says:** the catalogue and set sizes were committed on **2026-12-21 23:47** (4a9b481: data/full_sets/irg.tsv, controls, A7 set sizes). The 12-22 date fits only if "results" means the Evo 2 control readout (6b58bfb), and this row gives no hash to show which is meant.
- **Evidence:** `git log -- data/full_sets/irg.tsv` → 4a9b481 2026-12-21 23:47:08.

### 10. MISLEADING (minor): "The IRG spot ranks above 81% of them"
- **Where:** Results, Checks (post hoc), "Not any rare gene."
- **Source says:** 0.81 is the mean over species of the IRG spot's percentile among rare-gene spots (V = 0.8085). Per species it ranges from 0.49 (*A. dhakensis*) to 0.91, so "on average" is needed. The Methods say "averaged over species".
- **Evidence:** results/defense8/checks.json `summary.B_V_irg_percentile_among_rare_gene_spots` 0.8085; `species.*.B.irg_percentile_among_rare`.

### 11. INCONSISTENT (minor): *A. oleivorans* is missing from "What fills the spot when the IRG is absent"
- **Where:** the bullet list under "What fills the spot when the IRG is absent."
- **Source says:** the one IRG-lacking *A. oleivorans* genome with defense at the spot carries Septu (GCF_016106645.1). The list covers 5 genera/species but skips this one, so it reads as complete when it is not. The doc's list has the same gap.
- **Evidence:** results/defense8/readout.json `s__Acinetobacter oleivorans.systems_at_irg_spot_in_irg_neg` = Septu; results/defense8/checks.json `species.s__Acinetobacter oleivorans.A.rows`.

### 12. INCONSISTENT (minor): "All defense analyses ran on CPUs"
- **Where:** Methods, Computing.
- **Source says:** the DefensePredictor embeddings, which the very next sentence names, ran on a GPU (about 1.5 H100-hours). Suggest "All other defense analyses…".
- **Evidence:** docs/predictions_2026-12-23_defensepredictor.md line 80.

### 13. MISLEADING (minor): the guilt-by-association rank includes the IRG's own partner
- **Where:** Results, Scale: "Among 740 accessory non-defense families, IRGs rank 37th, just above the 95th percentile. Most families above them are…"
- **Source says:** one of the 36 families ranked above the IRGs is the IRG's own short partner (ranked 16th, D = 0.39). It is not independent; without it the IRGs rank 36th of 739. The number is correct as computed, but the family list should mention the partner.
- **Evidence:** docs/predictions_2026-12-23_defense_deep.md lines 216–217; results/defense3/readout.json `T5`.

### 14. INCONSISTENT (minor): residue 106 is "next to the switch I region"
- **Where:** Results, Two types.
- **Source says:** the project defines switch I as Irga6 91–111 and residue 106 as switch I Thr102 + 4. Residue 106 is therefore inside switch I, not next to it.
- **Evidence:** docs/predictions_2026-12-22_exp3.md line 23 ("s91 / switch I (91–111)"); docs/predictions_2026-12-21.md lines 28–30; docs/predictions_2026-12-22_p4b.md lines 11–12.

### 15. MISLEADING (minor): the robustness variants are described as alternatives
- **Where:** Results, Robustness: "These matched the controls also on the share of accessory genes nearby (R = 2.37) or on a nearby mobile-element gene (R = 2.15)."
- **Source says:** T1b matched on the accessory share *and* the mobile element. The Methods say this correctly ("A second variant also matched…"). Suggest "…and, in a second variant, also on…".
- **Evidence:** docs/predictions_2026-12-23_defense_deep.md lines 62–63.

### 16. MISLEADING (minor): Supplementary Table S2 is presented as the summary of disclosures but leaves some out
- **Where:** Methods, Pre-registration ("Deviations, bugs found before a readout, and anything seen early are disclosed in those documents and summarised in Supplementary Table S2"), and Table S2.
- **Left out:**
  - The tree software changed from the pre-registered IQ-TREE 2 to IQ-TREE 3.1.4 (A18a §4). The AU step was rerun after IQ-TREE overwrote the input file.
  - Before the P4b readout, the alternative F06 anchor residue was seen (P4b "Disclosed before the readout"). This bears on Supplementary Note 1.
  - Before P4b, the residue letters from A11/A11b were known.
  - After the fact-check, the hotspot record was corrected (567400a), and its positive-control range was fixed (e31d621).
  - In Exp 2a, DefenseFinder's model-version check was skipped after the GitHub rate limit.
- **Evidence:** docs/predictions_2026-12-23_preprint_checks.md lines 168–170 and 223; docs/predictions_2026-12-22_p4b.md lines 14–18 and 97–102; docs/predictions_2026-12-23_hotspot.md lines 229–237; results/exp2a/summary.md "Caveats".

### 17. INCONSISTENT (minor): "Six predictions were pre-registered" in Supplementary Note 1
- **Where:** Supplementary Note 1, first paragraph.
- **Source says:** the six bullets cover seven pre-registered tests. P1 and P2 are merged into "Method checks", and the insertion test (E3a) was pre-registered separately (A8, e8a8de5), not among the six.
- **Evidence:** docs/predictions_2026-12-21.md lines 46–53; docs/predictions_2026-12-22_exp3.md.

### 18. MISLEADING (minor): best match of the short partner in the PDB
- **Where:** Results, A short partner: "its best match in the Protein Data Bank is a mouse IRG (TGTP2)".
- **Source says:** "its best hits are a mouse IRG (TGTP2) and EngB". No raw BLAST output was found to check which one comes first.
- **Evidence:** docs/predictions_2026-12-23_defense_stage1.md lines 132–133.

### 19. MISLEADING (minor): phrasing of the new-species genome set is ambiguous
- **Where:** Results, New species: "from 2,200 GTDB species in the IRG genera that contribute no genome to the earlier sets."
- **Source says:** the exclusion applies to *species* (species with no Stage 1 or held-out IRG genome), within the 119 IRG genera. As written, "that contribute no genome" can be read as qualifying the genera. The Results also drop "chromosome-level", which the Methods include.
- **Evidence:** docs/predictions_2026-12-23_function.md lines 14–16; results/defense7/r1_readout.json `power.species` 2200.

### 20. INCONSISTENT (minor): "their partners" in the core tree clade, and "Each IRG" in Table 2
- **Where:** Results, Family ("all bacterial IRGs, their partners and 78 of 80 eukaryotic IRGs fall in one clade"); Table 2, row 4 ("Each IRG is a single IIGP GTPase domain…").
- **Source says:** the tree holds 34 of the 35 partners (one had no GTPase-domain hit). The domain-architecture result (T6b) covers the 226 main-set IRGs, not all 255.
- **Evidence:** results/defense6/tree_readout.json `n_tips.PARTNER` 34; docs/predictions_2026-12-23_defense_deep.md lines 229 and 245; results/defense3/readout.json `T6.b_architecture`.

### 21. UNVERIFIABLE: NCBI Datasets 18.44.1
- **Where:** Methods, Replications.
- **Searched:** results/, docs/, scripts/chimera/defense7_download.sh, scripts/chimera/defense8_download.sh, data/defense7, data/defense8, and git history (`git log -S"18.44"` hits only unrelated score values). No version record was found.

### 22. UNVERIFIABLE: HMMER 3.4 for the GTDB catalogue search
- **Where:** Methods, Catalogue.
- **Searched:** HMMER 3.4 is recorded only for the A16 Pfam run (docs/predictions_2026-12-23_defense_deep.md line 168) and in PADLOC domtblout headers. No log of the GTDB r232 search was found (data/raw/full holds only archives; scripts/chimera/gtdb_search.sbatch activates the `irg` conda env without printing a version). It is plausible, since the same env ran the Pfam step. The search parameters `-T 20 --domT 10` do match scripts/gtdb_search.py defaults.

### 23. UNVERIFIABLE: the catalogue contents promised under Data availability
- **Where:** Data and code availability: "the IRG catalogue (accession, coordinates, type, structure match)".
- **Source says:**
  - data/full_sets/irg.tsv (255 rows) has accession and coordinates but no type or structure column.
  - Type is in results/defense2/loci.tsv and results/ranking/ranked_irg_loci.tsv (226 rows only).
  - Structure match is in results/defense6/tm_scores.tsv.
  - No single file matches the description yet. This is fine if it is built before submission.

### 24. UNVERIFIABLE (low): two-decimal endpoints of the Q interval
- **Where:** Results ("0.79 (0.31–1.61)") and the Fig. 2B annotation.
- **Source says:** partner.json stores ci95 = [0.305, 1.605], already rounded to 3 decimals. The figure script rounds half-up again (`int(x*100+0.5)/100`). The true endpoints could be 0.30 and 1.60. Recording more decimals would settle it. This does not affect the verdict.
- **Evidence:** scripts/defense7_partner.py line 115; paper/make_figures.py line 158.

Lower-priority notes, not counted:
- The Methods say pyrodigal calls were used "for all defense analyses". But the family prevalence (Stage 1) and the cross-species turnover (Stage 2A) use GTDB's own Prodigal proteins for the non-IRG species representatives (docs/predictions_2026-12-23_defense_stage1.md lines 31–33; defense_stage2.md lines 26–27).
- The GTDB citation "Parks et al. 2026" describes release 10 (715,230 bacterial genomes). The data are r232: the local bac120_taxonomy_r232 has 878,998 bacterial genomes and 189,801 species. Cite it as the general GTDB reference, not as the description of r232.
- "Predicts 0.7" for CRISPR-Cas uses the raw matched-gene rate (14/3,386 × 178 = 0.74). With the genus-averaged rate the paper uses elsewhere (0.0058) it is about 1.0, and the doc says "about one locus". Either is defensible; the paper should say which.
- The A20b same-locus rule (b5fdb71, 07:50:10) was committed 12 s before data/defense8/locus/anchors.json was written and 71 s before the result commit (df60b71). defense8_locus.py was committed only with the result. "Written before it was computed" holds, but the margin is thin.

---

## What I checked and found correct, by section

**Abstract.** 189,801 species representatives (recounted from the r232 taxonomy); 255 IRGs, 245 genomes, 16 phyla (irg.tsv); TM 0.85; R 2.9 (2.866); 26.5% and 9.3%; 178 loci, 70 genera; p 0.0001; ratio 2.6 (ratio_d 2.634, recomputed from per-species means); the systems listed; U 0.874 → 87th percentile; U_units 0.897 → 90th; 7 loci; the post hoc comparisons; DefensePredictor calls none; new-species replication underpowered.

**Introduction.** "Rules committed before it was run" matches the git order for every row of S1. Every in-text citation has a reference entry, and every reference entry is cited (scripted cross-check).

**Catalogue.** 119 genera, 74 families, 16 phyla; Bacillota 78, Bacteroidota 45, Pseudomonadota 32, Cyanobacteriota 29, Planctomycetota 20 (gene counts). The rule is ≥60 bits, 300–450 aa, match start ≤120, complete gene. All 255 rows are partial = 00, length 305–444, min IIGP 60.0, max start 120. The complete-gene clause was in scripts/select_genes.py at 855da37 (18:58), and A6 (19:23) says the search had not yet run, so "fixed before the search ran" holds. 9824d39 (23:36) fixed a crash only, not the rule. 226 IRGs, 217 genomes, 105 genera, 29 held out (A7, 4a9b481, before any defense analysis).

**Types and partner.** Asp 118, Glu 102, Thr 5, Gln 1 (loci.tsv); 35 partners in 21 genera, median 216 aa, 33–37% identity; ESMFold partner matches DynA 23, IRG 12.

**Structure.** All 255 match an animal IRG best (IRGC 243, Irgb6 10, Irga6 2); median TM 0.853; best non-IRG median 0.418; median pLDDT 89.9 (recomputed from tm_scores.tsv). Rule: 80% and 0.5.

**Tree.** Strict P1 fails; core clade 255 + 34 + 78/80 with UFBoot 85; one MMR_HSR1 intruder; AU p 0.384; 106 columns; LG+R7.

**Neighbour test.** 27/178 = 15.2% and 252/3,386 = 7.4% (recomputed); genus averages 26.5% and 9.3%, R 2.87, p 1e-4; 30 genera and 9 phyla over all 226 (recomputed: 36 loci); no IRG called defense; Asp R 4.54, 82 loci, p 0.0005; Glu R 1.61, 90 loci, p 0.095; robustness 2.12–3.19; T1 2.37; T1b 2.15; distance 3.26 / 2.71 / 2.30; T2 14.7% vs 7.8%, R 1.88, p 0.031; dynamin-like 20.9% of 43; T5 D 0.231, 67 defense families with median 0.25, rank 37 of 740, 95.14th percentile; Exp 2a 4.2% vs 1.0%, Holm p 0.0023, negative by the median rule.

**CRISPR/RM.** No Cas at any IRG locus; 14/3,386; RM 3.01 (1.08–6.52); OTHER 3.32 (upper bound 5.23); CR-or-RM 2.62; Q 0.79; type I RM in 7 genera against a null 95th percentile of 5.

**Replications.** Held-out 0/28, matched 1.6%, median 4 vs 20 neighbours, LR 2.58 → 2.6. The power calculation is "descriptive, not pre-registered", committed with the result in 500867b. New species: 9,338 genomes, 2,200 species, 11 with an IRG, 6/11 loci, 41.7% vs 9.5% of 205 matched genes, R 4.39, p 0.0122, 6 genera, expected 2.04. The power commit 00efa95 (17:39:43) predates the defense-call output files (17:40–17:41) and the result 3dddd18. Leave-one-genus-out minimum 2.857; 4.8% vs 0.5%.

**Hotspot.**
- 14 species, 8,545 genomes (species.tsv sum; 8,546 listed, 1 missing FASTA).
- Pre-registration 9496021 (17:58) predates the accession list (18:00) and the IRG calls (18:55). defense8_analyze.py was committed before the readout.
- 9 species qualify; the reasons for each drop-out are correct.
- Every Table 1 cell matches readout.json after rounding.
- U 0.874, p 1/10,001; leave-one-genus-out 0.859–0.939; ratio 2.634; links 99.1% and 84.6%; 7 units in 5 genera; U_units 0.897.
- 215 = the sum of defense genomes at the spot, 0 IRG fragments; rare non-defense 0.529–0.659; rare defense 0.706–0.880; V 0.8085, p 0.0007.
- 6 of 9 species with one defining genome; baumannii 3 and Phascolarctobacterium 1 defense genomes.
- *A. baumannii*: 6/6 IRG carriers with other defense at the spot; McrBC and RM II within 10 genes.
- *A. oleivorans*: other defense at the spot = 1.0; only RM II within 10 genes.
- 7 species with 0.
- *Capnocytophaga*: RM IIG and Eleos are in different genomes (checks.json).
- *Phascolarctobacterium*: Cas.
- Other_Type_IV uses DefenseFinder RM_Type_IV profiles, so "type IV restriction" is fine.
- 95.5% and 77.7% identities.
- The post hoc labels match the commit order: readout 6a711a8 said "checks pending"; checks followed in f0a98b9.

**Table 2.** AUROC 0.951; Eleos 64.7%; 0 of 226 IRGs called; max 0.72; −4.45 vs −10.18; turnover p 0.79 over 19 genera ("opposite" by the rule); spacers 274 genomes, 11 IRG, 1 + 18 informative, 674 jumbo phages, 0 jumbo matches; T6b/T6c descriptive.

**Methods.** PF05049.20, PF01926.31 and the TIGR profiles (6 profiles in irg_search_5.hmm); `-T 20 --domT 10`; pyrodigal 3.7.1, table 11, contigs ≥1,000 nt; DefenseFinder 3.0.0 with models 3.1.0; PADLOC 2.0.0; MMseqs2 parameters; matching rules; permutation p formula; Pfam 39.0; 15 structure references; TM-align 20240303; IQ-TREE 3.1.4, UFBoot/SH-aLRT 1,000, AU 10,000 RELL; MinCED 0.4.2; BLAST+ 2.17.0; 27,551 phages downloaded 2026-12-23; 95%/95% match; 200 kb jumbo cutoff; ≥15 genomes rule; hotspot thresholds (80/80, 90%, 60 and 30 genes, ±0.15/×2 then ±0.25/×3, ≥10 controls, verdict cutoffs); DefensePredictor 1.1.2, Zenodo 17258204, log-odds 4, AUROC bar 0.80, ±2 window; GPU total ≈ 3.06 + 0.64 + 21.9 + 3.9 + ~1.5 + ~0.37 ≈ 31.4 h.

**Table S1.** Every listed hash exists, holds the stated document or results, and has the stated date. Each rules commit precedes its results commit (b5fdb71 is before df60b71, by 71 s). The only date problem is the catalogue row (finding 9).

**Table S2.** Each listed item matches its doc: 41/226 known from Exp 2a; gembase; partner missed by the coverage rule; 14 comparators near IRGs; ±2 window bug; 7 mis-cut proteins; TM-align parser bug; −3.38 score seen; feasibility error; BLAST id bug; R 3.10 known beforehand; *Acidaminococcus* disclosure; post hoc checks.

**Supplementary Note 1.** P1 256/256; P2 116/116; P3 105/105; P4 65th vs 91st; P4b 66th vs 35th, p 1.1e-4, 0.094 without translation factors; P5; P6 72% → 65%; E3a z +1.09; ρ 0.505; the conservation baseline reproduces the verdicts.

**Figures.**
- Fig. 1A bar values and title match irg.tsv. Fig. 1B medians 0.42 and 0.85; the caption's reference lists match the 15 references.
- Fig. 2A values match defense2/defense3. The primary CI 1.75–4.40 is the genus bootstrap from partner.json; the 1.5 bar for rare GTPases is noted in the caption.
- Fig. 2B loci counts are 0, 9 and 24 of 178. Its intervals match partner.json, and its Q annotation matches the text. The caption does not say what the solid line at R = 1 in panel B means.
- Fig. 3B u values, rare-gene means, † and ‡ markers, and U/p match readout.json, checks.json and locus.json.
