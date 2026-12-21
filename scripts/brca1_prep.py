#!/usr/bin/env python
"""Rebuild the Evo 2 BRCA1 notebook's inputs exactly (8,192-nt windows, GRCh37 chr17, Findlay 2018 SGE)."""
import gzip, json, sys
import pandas as pd
from Bio import SeqIO
d = sys.argv[1]; out = sys.argv[2]
df = pd.read_excel(f'{d}/41586_2018_461_MOESM3_ESM.xlsx', header=2)
df = df[['chromosome', 'position (hg19)', 'reference', 'alt', 'function.score.mean', 'func.class']]
df.columns = ['chrom', 'pos', 'ref', 'alt', 'score', 'class']
df['class'] = df['class'].replace(['FUNC', 'INT'], 'FUNC/INT')
with gzip.open(f'{d}/GRCh37.p13_chr17.fna.gz', 'rt') as h:
    chr17 = str(next(SeqIO.parse(h, 'fasta')).seq)
W = 8192
refs, idx = {}, []
with open(out, 'w') as fh:
    for r in df.itertuples():
        p = r.pos - 1
        s, e = max(0, p - W // 2), min(len(chr17), p + W // 2)
        ref = chr17[s:e]; k = min(W // 2, p)
        assert ref[k] == r.ref
        var = ref[:k] + r.alt + ref[k + 1:]
        if ref not in refs:
            refs[ref] = len(refs)
            fh.write(json.dumps({'kind': 'ref', 'i': refs[ref], 'seq': ref}) + '\n')
        fh.write(json.dumps({'kind': 'var', 'ref_i': refs[ref], 'lof': r._6 == 'LOF',
                             'pos': int(r.pos), 'alt': r.alt, 'seq': var}) + '\n')
print(len(df), 'variants', len(refs), 'reference windows', (df['class'] == 'LOF').sum(), 'LOF')
