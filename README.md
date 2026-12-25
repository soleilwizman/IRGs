# Antiphage defense genes are enriched in genomic regions containing bacterial IRG-like GTPases

The pooled neighborhood analysis includes 261 of 266 IRG-like loci with at least three matched controls. Averaged across 72 bacterial families, the rates are 18.7% versus 6.3% (ratio 2.97). The pooled ratio without taxonomic weighting is 2.48.

**Soleil Wizman** · Comparative genomics

[Read the preprint](paper/biorxiv/IRG_preprint_revised.pdf) · [Figure 2](paper/biorxiv/IRG_Figure2.pdf) · [Figure 4](paper/biorxiv/IRG_Figure4_ABC.pdf) · [Download the analysis archive](paper/biorxiv/IRG_data_revised.zip) · [Browse the analysis code](paper/biorxiv/code)

Across nine species representing seven distinct loci, bacterial IRG-like genes occupy regions enriched for defense annotations. The paired analysis shows why this finding cannot establish the function of individual genes. Among families sharing an interval and the same carrier genomes, masked proximity ranked the annotated family above its comparison with a mean win fraction of 0.504, counting ties as half.

## Check the reported results

From the repository root, use Python 3.12 and NumPy. The tested versions are CPython 3.12.14 and NumPy 2.3.5.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy==2.3.5
python paper/biorxiv/check_release.py
```

The check validates SHA-256 digests, compares the published scripts with the archive and runs the audit in a temporary directory. It checks the masked benchmark, paired comparison, Table 1 totals, pooled neighborhood estimates and partner interval. It uses the supplied tables and does not require a network connection once NumPy is installed.

## Scope and provenance

- [Analysis instructions](paper/biorxiv/code/README.md) describe the input files needed to regenerate family scores. Large intermediate Chimera annotations and pangenomes are external to this repository. The audit does not rerun genome annotation or establish antiviral function.
- [Editable manuscript](paper/biorxiv/source) includes the LaTeX source and four figures. Compile with Tectonic or XeLaTeX.
- [Study notes](docs) and [original analyses](scripts) preserve the exploratory record. Earlier drafts and rounded intermediate values are superseded by the [release](paper/biorxiv). Figure 4 is a retrospective annotation benchmark.
