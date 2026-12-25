# Antiphage defense genes are enriched in genomic regions containing bacterial IRG-like GTPases

The pooled neighborhood analysis includes 261 of 266 IRG-like loci with at least three matched controls. Averaged across 72 bacterial families, the rates are 18.7% versus 6.3% (ratio 2.97). The pooled ratio without taxonomic weighting is 2.48.

Across nine species, IRG sites ranked at the 87th percentile on average for defense gene occupancy in strains lacking the IRG. Seven species belonged to Pseudomonadota. When annotated and unannotated protein clusters shared a site and carrier genomes, proximity scores usually tied (weighted tie rate 94.0%, mean paired score 0.504). IRGs may contribute to phage defense or travel with mobile elements that carry defense genes. Their antiviral activity remains untested here.

## Manuscript and reproduction

- [Revised manuscript](IRG_preprint_revised.pdf) includes the shared-site comparison in Figure 4C.
- [Editable LaTeX source](source/IRGs.tex) includes the manuscript and bibliography. Follow [source instructions](source/README.md).
- [Data and analysis archive](IRG_data_revised.zip) includes the study tables, scripts, annotations used for reporting and full-precision defense-class interval. Extract into a new folder and run the following from inside it with NumPy installed.

```sh
python3 audit.py
```

The audit recomputes the benchmark summaries from exported scores, checks the pooled neighborhood estimates and secondary interval and reconstructs the paired control from pair tables. It does not regenerate the original genome annotations. The archive README describes those separate inputs and the commands for full scoring. One PADLOC table was unavailable. The 15-category benchmark is retrospective. The separately masked shared-site comparison uses 194 sites and 2,746 correlated pairs.

The release files supersede earlier draft PDFs and benchmark summaries. Check the distributed PDF and archive with shasum -a 256 -c SHA256SUMS from this folder.
