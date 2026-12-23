#!/usr/bin/env python
"""A19 R1 (reported only): Asp/Glu type of each new IRG = residue at the Irga6 position-106 column, as in Stage 1
(build_panel.irg_keys on data/align/full_irg.aln). New IRGs are added with mafft --add --keeplength.
Usage: defense7_types.py <irg proteins faa> -> data/defense7/irg_types.tsv"""
import subprocess, sys, tempfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from build_panel import irg_keys  # noqa: E402

faa = sys.argv[1]
with tempfile.TemporaryDirectory() as td:
    aln = subprocess.run(['mafft', '--add', faa, '--keeplength', '--quiet', '--thread', '8', 'data/align/full_irg.aln'],
                         capture_output=True, text=True, check=True).stdout
    p = Path(td) / 'a.aln'; p.write_text(aln); ki = irg_keys(str(p))
seq, n = {}, None
for l in open(faa):
    if l.startswith('>'): n = l[1:].split()[0]; seq[n] = ''
    else: seq[n] += l.strip()
with open('data/defense7/irg_types.tsv', 'w') as fh:
    fh.write('gene\ttype\n')
    for g, s in seq.items():
        k = [i for i, (lab, _) in ki.get(g, {}).items() if lab == 'res106']
        aa = s[k[0]] if k else '?'
        fh.write(f'{g}\t{aa}\n')
from collections import Counter
print(Counter(l.split('\t')[1].strip() for l in open('data/defense7/irg_types.tsv') if not l.startswith('gene')))
