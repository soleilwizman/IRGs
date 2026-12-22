#!/usr/bin/env python
"""A9b: cluster proteins at 60% identity per role (MMseqs2 easy-cluster), write kept gene names."""
import csv, subprocess, sys, tempfile
from pathlib import Path

W, OUT = Path(sys.argv[1]), Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
genes = list(csv.DictReader(open(W / 'genes.tsv'), delimiter='\t'))
prot, n = {}, None
for l in open(W / 'prot.fa'):
    if l.startswith('>'): n = l[1:].strip(); prot[n] = ''
    else: prot[n] += l.strip().rstrip('*')
sets = {k.strip() for k in open('data/panel_full/ctrl_noYchF_ids.txt') if k.strip()}
seta = {k.strip() for k in open('data/panel_full/ctrl_A2_ids.txt') if k.strip()}
roles = {'IRG': [g['name'] for g in genes if g['role'] == 'IRG'],
         'HK': [g['name'] for g in genes if g['role'] in ('Era', 'Der', 'EngB')],
         'CTRL_noYchF': [g['name'] for g in genes if g['role'] == 'CTRL' and g['protein_id'] in sets],
         'CTRL_A2': [g['name'] for g in genes if g['role'] == 'CTRL' and g['protein_id'] in seta]}
reps = {}
for role, names in roles.items():
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / 'in.fa'
        fa.write_text(''.join(f'>{i}\n{prot[nm]}\n' for i, nm in enumerate(names)))
        subprocess.run(['mmseqs', 'easy-cluster', str(fa), f'{td}/c', f'{td}/tmp', '--min-seq-id', '0.6',
                        '-c', '0.8', '--cov-mode', '0', '--threads', '8', '-v', '1'], check=True)
        r = {int(l.split('\t')[0]) for l in open(f'{td}/c_cluster.tsv')}
    reps[role] = [names[i] for i in sorted(r)]
    print(f'{role}: {len(names)} proteins -> {len(reps[role])} clusters')
for tag in ('noYchF', 'A2'):
    keep = reps['IRG'] + reps['HK'] + reps[f'CTRL_{tag}']
    (OUT / f'keep_{tag}.txt').write_text('\n'.join(keep) + '\n')
