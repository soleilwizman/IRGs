# Bacterial IRG-like GTPases occupy antiphage defense hotspots

The main finding concerns genomic intervals. Among families occupying the same site in identical carrier genomes, the masked proximity score gave a mean paired win fraction of 0.504. These analyses cannot assign antiviral activity to an individual protein.

## Manuscript and reproduction

- [Revised manuscript](IRG_preprint_revised.pdf) includes Figure 4A–C on page 6.
- [Editable source](source/article.txt) and [renderer](source/render.py) generate the manuscript and the standalone figure. Follow [source instructions](source/README.md).
- [Data and analysis archive](IRG_data_revised.zip) includes the study tables, scripts, annotations used for reporting and full-precision partner interval. Extract into a new folder and run the following from inside it with NumPy installed.

```sh
python3 audit.py
```

The audit recomputes the benchmark summaries from exported scores, checks the held-out median and interval and reconstructs the paired control from pair tables. It does not regenerate the original genome annotations. The archive README describes those separate inputs and the commands for full scoring. One PADLOC table was unavailable. The 15-category benchmark is retrospective. The separately masked shared-site comparison uses 194 sites and 2,746 correlated pairs.

The release files supersede earlier draft PDFs and benchmark summaries. Check the distributed PDF and archive with shasum -a 256 -c SHA256SUMS from this folder.
