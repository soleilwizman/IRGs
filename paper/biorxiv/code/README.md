# Bacterial IRG-like GTPases occupy antiphage defense hotspots

## Checking the reported comparisons

Run `python3 audit.py` from the extracted directory with Python 3.11 or later and NumPy. No network access or original repository is required. This verifies the family and site summaries, recomputes the IRG ranks and threshold sensitivity analyses, checks Table 1 totals, and recalculates the matched-pair estimates. It regenerates ranks.csv and matched.csv.

The main results use the row with masked=True, subset=all and unit=site in summary.tsv. Column names neighbour, hotspot and combined refer to mean within-species AUROCs. A site group is a flank pair within one species and one annotation label. The same flanks may occur in either class. In families.tsv, positive indicates annotation and panel lists the corresponding withheld categories. Never combine masked and unmasked records. Each row of species.jsonl contains the species, mask status, IRG proximity and hotspot scores, three blocks of results and represented categories. The blocks summarize families, sites and sites after exclusion of Cas and restriction types I–III. Each block contains threshold counts for controls and positives followed by three AUROCs. The second and third counts in each category correspond to rank at least 0.75, and rank at least 0.75 with proximity above zero.

The separate paired test uses all eligible unannotated families and a majority annotation requirement for the positive family. Each headerless pair file lists species, local interval index, positive and comparison hotspot scores, two unmasked proximity scores, and the same two proximity scores after masking the positive system in both windows. Interval indices have meaning only within species. The analysis weights pairs within sites, then sites within species, then species equally. Ties receive half credit. The 2,746 comparisons are correlated and are not independent observations.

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

The data and results folders also include the original 255-gene catalogue, structural scores, matched-locus summaries, replication records and hotspot controls. The three main gene sets differ. The catalogue contains 255 loci, the matched neighborhood comparison uses 178 and the site analysis uses nine species from expanded searches. The paired benchmark uses system-instance masking, whereas Figure 4A–B withholds 15 annotation categories. Neither comparison provides an experimental label for each local protein. The manuscript uses the submitted organism and type-match information documented in taxonomy.json for the one discordant assembly.

## Corrections and precision

Figure 4C uses matched.csv. The shared-site sample comprises 2,746 pairs at 194 sites. The primary score panel and the paired analysis have different family eligibility and masking rules.

The held-out median uses avail for the 28 entries with n_matched >= 3 in results/defense5/loci.tsv. Use results/defense7/partner_precision.json for the two-decimal interval. The older partner.json stores rounded endpoints. To regenerate the full-precision table from the original DefenseFinder and PADLOC files, run python3 partner_precision.py --d /path/to/irg-evo2/data/defense2/chimera from this directory. The source annotation files are external to this archive.
