# Antiphage defense genes are enriched in genomic regions containing bacterial IRG-like GTPases

## Checking the reported comparisons

Run `python3 audit.py` from the extracted directory with Python 3.11 or later and NumPy. No network access or original repository is required. This verifies the protein cluster and site summaries, recomputes the IRG ranks and threshold sensitivity analyses, checks Table 1 totals, and recalculates the matched-pair estimates. It regenerates ranks.csv and matched.csv.

The Figure 4 benchmark uses the row with masked=True, subset=all and unit=site in summary.tsv. Column names neighbour, hotspot and combined refer to mean within-species AUROCs. A site group is a flank pair within one species and one annotation label. The same flanks may occur in either class. In families.tsv, positive indicates annotation and panel lists the corresponding withheld categories. Never combine masked and unmasked records. Each row of species.jsonl contains the species, mask status, IRG proximity and hotspot scores, three blocks of results and represented categories. The blocks summarize families, sites and sites after exclusion of Cas and restriction types I–III. Each block contains threshold counts for controls and positives followed by three AUROCs. The second and third counts in each category correspond to rank at least 0.75, and rank at least 0.75 with proximity above zero.

The separate paired test uses all eligible unannotated protein clusters and a majority annotation requirement for the positive cluster. Each headerless pair file lists species, local interval index, positive and comparison hotspot scores, two unmasked proximity scores, and the same two proximity scores after masking the positive system in both windows. Interval indices have meaning only within species. The analysis weights pairs within sites, then sites within species, then species equally. Ties receive half credit. The 2,746 comparisons are correlated and are not independent observations.

## From precomputed annotations

Full regeneration requires the original project’s data/defense8/chimera directories genes, pan, df and padloc. These large inputs are not bundled. The included working sets and readout preserve the selection criteria. One assembly, GCF_048549195.1, had no PADLOC calls table despite a completion marker. The analyses treated this as no available PADLOC calls. The main masked score uses DefenseFinder alone.

With those directories present, start in this extracted folder and run the commands below in order. The auxiliary pair analysis writes intermediate family tables for each species.

```
export IRG_ROOT="$PWD"
python3 benchmark.py .
python3 bench.py
python3 pairs.py
python3 audit.py
```

## Figure 2 and pooled neighborhood results

Run python3 neighborhood.py to reproduce the 10,000 one-sided within-locus permutations for each reported grouping. The inclusion rule and family weighting were documented before the pooled calculation, after earlier genus-level results were known. The P values are nominal and conditional on these choices.

neighborhood.tsv contains 266 distinct locus IDs, the GTDB genus, family and phylum, available flanking genes, number of matched controls, focal defense linkage (0 or 1), and linked control count. The latter count is recovered by rounding the saved control fraction times its denominator (at most 20). Catalogue assembly IDs match data/full_sets/irg.tsv after stripping the RS_ or GB_ prefix. The other 11 loci each represent an additional species. All 261 loci with at least three controls enter Figure 2. The figure uses the same file bundled with the manuscript. The site analysis uses nine species from the strain search.

The defense-class preference calculation retains a separate 178-locus subset. Use results/defense7/partner_precision.json for the two-decimal interval. To regenerate it from external annotation files, run python3 partner_precision.py --d /path/to/irg-evo2/data/defense2/chimera from this folder. Archive tables preserve the historical inputs for the secondary analyses. See taxonomy.json for the discordant assembly discussed in Methods.

## Sensitivity analyses

Run python3 sensitivity.py from the extracted archive. match0.json adds accessory content matching. match1.json also matches nearby mobile-element markers. Each record contains the genus, taxonomic family, focal linkage indicator f and control indicator vector mv. The script permutes labels within matched sets and weights taxonomic families equally. It runs 10,000 permutations per comparison using seed 20261223.

## Additional checks

The audit runs check_evidence.py to verify structural scores, short partners, site ranks and weighted ties. It reconstructs integer defense counts from the site frequencies and denominators and repeats 10,000 null draws for both weighting schemes. Of 2,746 pairs, 2,365 tied before weighting. The mean tie rate was 94.0% after averaging within sites, then within species and finally across species. The audit also runs paper/posthoc_review_checks.py on the exported matched controls and compares its output with the archived results.
