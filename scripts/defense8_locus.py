#!/usr/bin/env python
"""A20b (docs/predictions_2026-12-23_hotspot.md): are the IRG spots of different species the same locus?
Species A -> B if both of A's anchor proteins have their best hit (>= 40% identity, >= 80% query coverage) in one IRG+ genome
of B within 30 genes of an IRG on the same contig. Links are symmetric; connected groups are units. Re-scores U over units.
Writes results/defense8/locus.json."""
import csv, json, re, subprocess, tempfile
from collections import defaultdict
from pathlib import Path
import numpy as np

SEED, WIN = 20261223, 30
L = Path('data/defense8/locus'); G = Path('data/defense8/chimera/genes'); R = Path('results/defense8')
tag = lambda sp: re.sub(r'[^A-Za-z0-9]', '_', sp.replace('s__', ''))
A = json.load(open(L / 'anchors.json')); anchors, pos = A['anchors'], A['irg_pos']
irg = {r['gene'] for r in csv.DictReader(open('data/defense8/irg_genes.tsv'), delimiter='\t')}


def faa(asm):
    out, n = {}, None
    for l in open(L / 'prot' / f'{asm}.faa'):
        if l.startswith('>'): n = f"{asm}|{l[1:].split()[0]}"; out[n] = []
        else: out[n].append(l.strip())
    return {k: ''.join(v) for k, v in out.items()}


seqs = {}
for a in {x.split('|')[0] for v in anchors.values() for x in v} | {a for v in pos.values() for a in v}: seqs.update(faa(a))
place = {}
for sp, asms in pos.items():
    for a in asms:
        for l in open(G / f'{a}.tsv'):
            f = l.rstrip('\n').split('\t'); place[f[0]] = (sp, a, f[4], int(f[5]))
irg_at = defaultdict(list)
for g in irg:
    if g in place: sp, a, c, i = place[g]; irg_at[(a, c)].append(i)

def search(qs, ts):
    with tempfile.TemporaryDirectory() as td:
        q, t = Path(td) / 'q.faa', Path(td) / 't.faa'
        q.write_text(''.join(f'>{k}\n{seqs[k]}\n' for k in qs)); t.write_text(''.join(f'>{k}\n{seqs[k]}\n' for k in ts))
        subprocess.run(['mmseqs', 'easy-search', str(q), str(t), f'{td}/o.m8', f'{td}/tmp', '-v', '1',
                        '--format-output', 'query,target,fident,qcov,bits'], check=True)
        return [l.rstrip('\n').split('\t') for l in open(f'{td}/o.m8')]

targets = [g for g in place]
hits = search([x for v in anchors.values() for x in v], targets)
best = {}  # (anchor, target genome) -> best target gene
for q, t, fid, qc, bits in hits:
    if float(fid) < 0.40 or float(qc) < 0.80: continue
    k = (q, t.split('|')[0])
    if k not in best or float(bits) > best[k][1]: best[k] = (t, float(bits))
sp_of_anchor = {x: sp for sp, v in anchors.items() for x in v}
links, detail = set(), []
for spA, (a1, a2) in anchors.items():
    for spB, asms in pos.items():
        if spB == spA: continue
        for g in asms:
            ok = []
            for an in (a1, a2):
                b = best.get((an, g))
                if not b: ok.append(False); continue
                _, _, c, i = place[b[0]]
                ok.append(any(abs(i - j) <= WIN for j in irg_at.get((g, c), [])))
            if all(ok):
                links.add(frozenset((spA, spB))); detail.append((spA, spB, g)); break
# connected components
sps = sorted(anchors); parent = {s: s for s in sps}
def find(x):
    while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
    return x
for l in links:
    a, b = tuple(l); parent[find(a)] = find(b)
units = defaultdict(list)
for s in sps: units[find(s)].append(s)
units = sorted(units.values(), key=lambda u: (-len(u), u))
# per-species u and null pools from the spot tables
pool = {}
for sp in sps:
    rows = list(csv.DictReader(open(R / f'spots_{tag(sp)}.tsv'), delimiter='\t'))
    d0 = [float(r['d']) for r in rows if r['is_irg_spot'] == '1'][0]
    pool[sp] = np.array([d0] + [float(r['d']) for r in rows if r['is_irg_spot'] == '0'])
def u_j(p, j): x = p[j]; rest = np.delete(p, j); return ((rest < x).sum() + 0.5 * (rest == x).sum()) / len(rest)
u = {sp: u_j(pool[sp], 0) for sp in sps}
Uu = float(np.mean([np.mean([u[s] for s in un]) for un in units]))
upools = {sp: np.array([u_j(pool[sp], j) for j in range(len(pool[sp]))]) for sp in sps}
rng = np.random.default_rng(SEED); ge = 0
for _ in range(10000):
    draw = {sp: upools[sp][rng.integers(len(upools[sp]))] for sp in sps}
    if np.mean([np.mean([draw[s] for s in un]) for un in units]) >= Uu: ge += 1
p = (1 + ge) / 10001
verdict = ('Underpowered' if len(units) < 5 else 'Hotspot supported' if Uu >= 0.75 and p < 0.01 else 'Not a hotspot' if Uu <= 0.60 else 'Inconclusive')
# IRG identity between linked species
irg_seq = [g for g in irg if g in seqs and g in place]
ih = search(irg_seq, irg_seq); best_id = defaultdict(float)
for q, t, fid, qc, bits in ih:
    a, b = place[q][0], place[t][0]
    if a != b: best_id[frozenset((a, b))] = max(best_id[frozenset((a, b))], float(fid))
out = dict(units=units, n_units=len(units), links=[sorted(l) for l in links], link_genomes=detail,
           U_units=round(Uu, 4), p=p, verdict=verdict, u_by_species={s: round(float(v), 4) for s, v in u.items()},
           irg_identity_linked={' / '.join(sorted(l)): round(best_id[l], 3) for l in links},
           irg_identity_all_pairs={' / '.join(sorted(k)): round(v, 3) for k, v in sorted(best_id.items(), key=lambda kv: -kv[1])})
json.dump(out, open(R / 'locus.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
