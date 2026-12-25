# Manuscript source

Compile IRGs.tex from this directory with Tectonic or XeLaTeX (two passes). Times New Roman is preferred, with TeX Gyre Termes as a fallback. The four figures are included. The neighborhood, species and matched comparison tables are checked against the supplement by the release audit.

Optional citation check: use Python with bibtexparser 1.4.3 and put the checkout of [eng-tools/pypaper](https://github.com/eng-tools/pypaper/tree/d25fea2f0c677604ce5e708a1717c3be0869e7cf) on PYTHONPATH. Run `python check_citations.py`. This checks citation keys against the inline references. It does not verify the contents of the cited publications.
