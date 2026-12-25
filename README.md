# Antiphage defense genes are enriched in genomic regions containing bacterial IRG-like GTPases

The pooled neighborhood analysis includes 261 of 266 IRG-like loci with at least three matched controls. Averaged across 72 bacterial families, the rates are 18.7% versus 6.3% (ratio 2.97). The pooled ratio without taxonomic weighting is 2.48.

**Soleil Wizman** · Comparative genomics

[Read the preprint](paper/biorxiv/IRG_preprint_revised.pdf) · [Figure 2](paper/biorxiv/IRG_Figure2.pdf) · [Figure 4](paper/biorxiv/IRG_Figure4_ABC.pdf) · [Download the analysis archive](paper/biorxiv/IRG_data_revised.zip) · [Browse the analysis code](paper/biorxiv/code)

Across nine species, IRG sites ranked at the 87th percentile on average for defense gene occupancy in strains lacking the IRG. Seven species belonged to Pseudomonadota. When annotated and unannotated protein clusters shared a site and carrier genomes, proximity scores usually tied (weighted tie rate 94.0%, mean paired score 0.504). IRGs may contribute to phage defense or travel with mobile elements that carry defense genes. Their antiviral activity remains untested here.

## Check the reported results

From the repository root, use Python 3.12 and NumPy. The tested versions are CPython 3.12.14 and NumPy 2.3.5.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy==2.3.5
python paper/biorxiv/check_release.py
```

The check validates SHA-256 digests, compares the published scripts with the archive and runs the audit in a temporary directory. It checks the masked benchmark, paired comparison, Table 1 totals, pooled neighborhood estimates and defense-class interval. It uses the supplied tables and does not require a network connection once NumPy is installed.

## Scope and provenance

- [Analysis instructions](paper/biorxiv/code/README.md) describe the input files needed to regenerate protein cluster scores. Large intermediate Chimera annotations and pangenomes are external to this repository. The audit does not rerun genome annotation or establish antiviral function.
- [Editable manuscript](paper/biorxiv/source) includes the LaTeX source and four figures. Compile with Tectonic or XeLaTeX.
- [Study notes](docs) and [original analyses](scripts) document earlier work. The [current release](paper/biorxiv) supersedes earlier drafts. Section 4.3 describes when the pooled analysis criteria were set. Figure 4 reports a separate retrospective annotation benchmark.
