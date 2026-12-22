#!/usr/bin/env python
"""A11 step 1: the 189 P4 controls (same selection as analyze_full.py), their MAFFT index for Irga6 98-112,
and MMseqs2 families (30% identity, 80% coverage). Writes data/r106/{controls.faa, controls.tsv, families.tsv}."""
import csv, json, subprocess, sys
from pathlib import Path
from Bio import AlignIO
sys.path.insert(0, str(Path(__file__).parent))
from build_panel import irg_keys  # noqa

O = Path('data/r106'); O.mkdir(parents=True, exist_ok=True)
genes = {g['name']: g for g in csv.DictReader(open('data/windows_full/genes.tsv'), delimiter='\t')}
prot, n = {}, None
for l in open('data/windows_full/prot.fa'):
    if l.startswith('>'): n = l[1:].strip(); prot[n] = ''
    else: prot[n] += l.strip()
keep = {l.strip() for l in open('data/panel_full/ctrl_noYchF_ids.txt') if l.strip()}
ka = irg_keys('data/align/full_all.aln')
# Irga6 98-112 columns -> per-protein residue index
aln = AlignIO.read('data/align/full_all.aln', 'fasta')
ref = next(r for r in aln if r.id.startswith('Irga6'))
col, k = {}, 0
for i, ch in enumerate(str(ref.seq)):
    if ch != '-': k += 1; col[k] = i
rows = {r.id: str(r.seq) for r in aln}
def idx_at(pid, pos):
    s = rows[pid]; c = col[pos]
    if s[c] == '-': return None
    return sum(1 for ch in s[:c] if ch != '-')
ctrl = []
for nm, g in genes.items():
    if g['role'] != 'CTRL' or g['protein_id'] not in keep: continue
    k106 = [i for i, (lab, _) in ka.get(g['protein_id'], {}).items() if lab == 'res106']
    if not k106: continue
    i98, i112 = idx_at(g['protein_id'], 98), idx_at(g['protein_id'], 112)
    ctrl.append(dict(name=nm, protein_id=g['protein_id'], genus=g['genus'], length=len(prot[nm]), mafft106=k106[0],
                     aa_mafft106=prot[nm][k106[0]], i98=i98, i112=i112))
print('P4 controls:', len(ctrl))
with open(O / 'controls.faa', 'w') as f:
    for c in ctrl: f.write(f">{c['protein_id']}\n{prot[c['name']]}\n")
subprocess.run(['mmseqs', 'easy-cluster', str(O / 'controls.faa'), str(O / 'fam'), str(O / 'tmp'), '--min-seq-id', '0.3', '-c', '0.8',
                '--cov-mode', '0', '-v', '1'], check=True)
fam = {}
for l in open(O / 'fam_cluster.tsv'):
    r, m = l.split(); fam[m] = r
sizes = {}
for m, r in fam.items(): sizes[r] = sizes.get(r, 0) + 1
order = sorted(sizes, key=lambda r: (-sizes[r], r))
fid = {r: f'F{i + 1:02d}' for i, r in enumerate(order)}
for c in ctrl: c['family'] = fid[fam[c['protein_id']]]; c['family_rep'] = fam[c['protein_id']]
with open(O / 'controls.tsv', 'w') as f:
    w = csv.DictWriter(f, list(ctrl[0]), delimiter='\t'); w.writeheader(); w.writerows(ctrl)
cum = 0
with open(O / 'families.tsv', 'w') as f:
    f.write('family\trep\tsize\tcum_frac\n')
    for r in order:
        cum += sizes[r]; f.write(f'{fid[r]}\t{r}\t{sizes[r]}\t{cum / len(ctrl):.3f}\n')
print(open(O / 'families.tsv').read())
