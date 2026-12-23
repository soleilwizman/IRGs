#!/usr/bin/env python
"""A20 step 2: IRG+/IRG- per genome, working set per species (all IRG+ plus up to 300 IRG-, seed 20261223:<species>),
and the species that go on (>= 1 IRG+ and >= 5 IRG-). Usage: defense8_choose.py <defense8 dir on scratch>"""
import csv, json, random, sys
from collections import defaultdict
from pathlib import Path

O = Path(sys.argv[1]); D = Path('data/defense8')
gen = {r['accession']: r for r in csv.DictReader(open(D / 'genomes.tsv'), delimiter='\t')}
stats = json.load(open(O / 'call_stats.json'))
called = {p.stem for p in (O / 'genes').glob('*.tsv')} - set(stats.get('failed', {}))
irg = defaultdict(list)
for r in csv.DictReader(open(O / 'irg_calls.tsv'), delimiter='\t'):
    if r['is_irg'] == '1': irg[r['assembly']].append(r['gene'])
by_sp = defaultdict(list)
for a in sorted(called): by_sp[gen[a]['species']].append(a)
rows, work = [], []
for sp, asms in sorted(by_sp.items()):
    pos = [a for a in asms if a in irg]; neg = [a for a in asms if a not in irg]
    go = len(pos) >= 1 and len(neg) >= 5
    negw = sorted(random.Random(f'20261223:{sp}').sample(neg, min(300, len(neg)))) if go else []
    rows.append(dict(species=sp, genus=gen[asms[0]]['genus'], genomes=len(asms), irg_pos=len(pos), irg_neg=len(neg),
                     goes_on=int(go), working=len(pos) + len(negw) if go else 0))
    if go:
        for a in pos: work.append((a, sp, gen[a]['genus'], 1))
        for a in negw: work.append((a, sp, gen[a]['genus'], 0))
with open(D / 'species.tsv', 'w') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
with open(D / 'working.tsv', 'w') as fh:
    fh.write('assembly\tspecies\tgenus\tirg\n'); [fh.write('\t'.join(map(str, x)) + '\n') for x in work]
with open(D / 'irg_genes.tsv', 'w') as fh:
    fh.write('gene\tassembly\n'); [fh.write(f'{g}\t{a}\n') for a, gs in sorted(irg.items()) for g in gs]
for r in rows: print(r)
print('working genomes', len(work), 'species going on', sum(r['goes_on'] for r in rows))
