"""A16: pick Pfam-A profiles by the pre-registered rules (mobile-element markers, GTPases) and write them out.
Usage: python defense3_pfam_select.py Pfam-A.hmm out_dir"""
import sys, re
from pathlib import Path
src, out = sys.argv[1], Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
GTP_NAMES = {'Dynamin_N', 'GTP_EFTU', 'MMR_HSR1', 'AIG1', 'Septin', 'Ras', 'Arf', 'Roc', 'GBP', 'IIGP', 'FeoB_N',
             'RsgA_GTPase', 'Gtr1_RagA'}
MGE_KW = ('integrase', 'transposase', 'recombinase', 'resolvase')
GTP_KW = ('gtpase', 'gtp-binding', 'gtp binding')
sel = {'mge': [], 'gtp': []}; rec = []; meta = []
def flush():
    if not rec: return
    txt = ''.join(rec); name = re.search(r'^NAME\s+(\S+)', txt, re.M).group(1)
    acc = re.search(r'^ACC\s+(\S+)', txt, re.M).group(1); m = re.search(r'^DESC\s+(.*)$', txt, re.M)
    desc = m.group(1).strip() if m else ''
    d = desc.lower()
    if any(k in d for k in MGE_KW): sel['mge'].append(txt); meta.append(('mge', acc, name, desc))
    if name in GTP_NAMES or any(k in d for k in GTP_KW): sel['gtp'].append(txt); meta.append(('gtp', acc, name, desc))
for line in open(src):
    rec.append(line)
    if line.startswith('//'): flush(); rec = []
for k, v in sel.items(): open(out / f'{k}.hmm', 'w').write(''.join(v))
with open(out / 'selected.tsv', 'w') as fh:
    fh.write('set\tacc\tname\tdesc\n'); [fh.write('\t'.join(x) + '\n') for x in meta]
print({k: len(v) for k, v in sel.items()})
