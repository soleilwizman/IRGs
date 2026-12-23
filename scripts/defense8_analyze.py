#!/usr/bin/env python
"""A20 readout (docs/predictions_2026-12-23_hotspot.md): is the IRG's spot a defense hotspot in strains that lack the IRG?
Inputs in --d (copied from Chimera irg/defense8): genes/<asm>.tsv, df/, padloc/, pan/<species>_cluster.tsv.gz.
Also data/defense8/{working.tsv, irg_genes.tsv}. Writes results/defense8/{readout.json, species.tsv, spots_<species>.tsv}."""
import argparse, csv, glob, gzip, json, re
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

SEED, CORE, MAXGAP, NEAR = 20261223, 0.9, 60, 30
R = Path('results/defense8'); R.mkdir(parents=True, exist_ok=True)


def tag(sp): return re.sub(r'[^A-Za-z0-9]', '_', sp.replace('s__', ''))


def defense_marks(D, asm):
    prim, types = set(), defaultdict(set)
    for f in glob.glob(str(D / 'df' / asm / '*defense_finder_genes.tsv')):
        for r in csv.DictReader(open(f), delimiter='\t'):
            g = f"{asm}|{r['hit_id']}"; prim.add(g); types[g].add('DF:' + r['type'])
    for f in glob.glob(str(D / 'padloc' / asm / '*_padloc.csv')):
        for r in csv.DictReader(open(f)):
            s = r['system']
            if s == 'DMS_other' or s.startswith('PDC-'): continue
            g = f"{asm}|{r['target.name']}"; prim.add(g); types[g].add('PL:' + s)
    return prim, types


def species_readout(sp, asms, irgpos, irg_genes, D):
    fam = {}
    for l in gzip.open(D / 'pan' / f'{tag(sp)}_cluster.tsv.gz', 'rt'):
        rep, m = l.rstrip('\n').split('\t'); fam[m] = rep
    contigs, prim, types = {}, {}, {}
    for a in asms:
        cs = defaultdict(list)
        for l in open(D / 'genes' / f'{a}.tsv'):
            f = l.rstrip('\n').split('\t'); cs[f[4]].append((int(f[5]), f[0]))
        contigs[a] = {c: [g for _, g in sorted(v)] for c, v in cs.items()}
        prim[a], types[a] = defense_marks(D, a)
    n = len(asms); copies = defaultdict(Counter)
    for a in asms:
        for genes in contigs[a].values():
            for g in genes: copies[fam.get(g, g)][a] += 1
    core = {f for f, c in copies.items() if len(c) >= CORE * n and sum(1 for v in c.values() if v == 1) >= CORE * n}
    def single(a, g): return copies[fam.get(g, g)][a] == 1

    # spots in every working genome: consecutive core-family genes on a contig, both single-copy, <= MAXGAP genes between
    spots = defaultdict(dict)  # key -> asm -> interval gene list
    for a in asms:
        for genes in contigs[a].values():
            ci = [i for i, g in enumerate(genes) if fam.get(g, g) in core]
            for i, j in zip(ci, ci[1:]):
                gi, gj = genes[i], genes[j]; fi, fj = fam.get(gi, gi), fam.get(gj, gj)
                if fi == fj or not (single(a, gi) and single(a, gj)) or j - i - 1 > MAXGAP: continue
                spots[frozenset((fi, fj))][a] = genes[i + 1:j]
    # the IRG spot: nearest core gene each side of each IRG (same contig, within NEAR genes, single-copy)
    pair_genomes = defaultdict(set); other_irg_spots = Counter(); irg_contexts = Counter()
    irg_in_spot = set()
    for key, per in spots.items():
        if any(g in irg_genes for v in per.values() for g in v): irg_in_spot.add(key)
    for a in sorted(irgpos):
        for genes in contigs[a].values():
            for i, g in enumerate(genes):
                if g not in irg_genes: continue
                for k in range(max(0, i - 10), min(len(genes), i + 11)):
                    for t in types[a].get(genes[k], ()): irg_contexts[t] += 1
                L = next((genes[k] for k in range(i - 1, max(-1, i - 1 - NEAR), -1) if fam.get(genes[k], genes[k]) in core), None)
                Rr = next((genes[k] for k in range(i + 1, min(len(genes), i + 1 + NEAR)) if fam.get(genes[k], genes[k]) in core), None)
                if L and Rr and single(a, L) and single(a, Rr) and fam.get(L, L) != fam.get(Rr, Rr):
                    pair_genomes[frozenset((fam.get(L, L), fam.get(Rr, Rr)))].add(a)
    out = dict(species=sp, genomes=n, irg_pos=len(irgpos), core_families=len(core), spots=len(spots))
    if not pair_genomes: return {**out, 'status': 'no IRG spot defined (IRG not flanked by core genes)'}, None
    key = max(pair_genomes, key=lambda k: (len(pair_genomes[k]), [-ord(c) for c in min(pair_genomes[k])]))
    out['irg_spot_support'] = f'{len(pair_genomes[key])}/{len(irgpos)} IRG+ genomes'
    out['other_irg_spots'] = sorted((len(v) for k, v in pair_genomes.items() if k != key), reverse=True)
    neg = [a for a in asms if a not in irgpos]

    def measure(k):
        per = spots.get(k, {}); inf = [a for a in neg if a in per]
        if not inf: return dict(n_inf=0)
        d = np.mean([any(g in prim[a] for g in per[a]) for a in inf]); aa = np.mean([len(per[a]) > 0 for a in inf])
        return dict(n_inf=len(inf), d=float(d), a=float(aa), m=float(np.mean([len(per[a]) for a in inf])))
    F = measure(key); out.update(irg_spot_informative=F['n_inf'])
    if F['n_inf'] < 5: return {**out, 'status': 'fewer than 5 informative IRG- genomes'}, None
    allm = {k: measure(k) for k in spots if k != key and k not in irg_in_spot}
    elig = {k: v for k, v in allm.items() if v['n_inf'] >= 0.5 * F['n_inf']}
    def match(da, fac, mcap):
        lo, hi = (0, mcap) if F['m'] < 1 else (F['m'] / fac, F['m'] * fac)
        return {k: v for k, v in elig.items() if abs(v['a'] - F['a']) <= da and lo <= v['m'] <= hi}
    C = match(0.15, 2, 2); widened = False
    if len(C) < 10: C = match(0.25, 3, 3); widened = True
    out.update(irg_spot_d=round(F['d'], 4), irg_spot_a=round(F['a'], 4), irg_spot_m=round(F['m'], 2), n_controls=len(C),
               widened=widened, eligible_spots=len(elig))
    if len(C) < 10: return {**out, 'status': 'fewer than 10 matched controls'}, None
    dc = np.array([v['d'] for v in C.values()])
    u = float(((dc < F['d']).sum() + 0.5 * (dc == F['d']).sum()) / len(dc))
    # IRG+ genomes: defense other than the IRG at the IRG spot
    perk = spots.get(key, {}); posinf = [a for a in irgpos if a in perk]
    dplus = float(np.mean([any(g in prim[a] and g not in irg_genes for g in perk[a]) for a in posinf])) if posinf else None
    at_spot = Counter(t for a in neg if a in perk for t in set().union(*[types[a].get(g, set()) for g in perk[a]]) if perk[a])
    out.update(status='qualifies', u=round(u, 4), control_d_median=round(float(np.median(dc)), 4), control_d_mean=round(float(dc.mean()), 4),
               irg_pos_spot_defense_other_than_irg=dplus, irg_pos_with_spot=len(posinf),
               systems_at_irg_spot_in_irg_neg=at_spot.most_common(12), systems_near_irg_in_irg_pos=irg_contexts.most_common(12),
               shared_systems=sorted(set(at_spot) & set(irg_contexts)))
    with open(R / f'spots_{tag(sp)}.tsv', 'w') as fh:
        fh.write('spot\tis_irg_spot\tn_inf\td\ta\tm\n')
        fh.write(f"{'|'.join(sorted(key))}\t1\t{F['n_inf']}\t{F['d']:.4f}\t{F['a']:.4f}\t{F['m']:.2f}\n")
        for k, v in C.items(): fh.write(f"{'|'.join(sorted(k))}\t0\t{v['n_inf']}\t{v['d']:.4f}\t{v['a']:.4f}\t{v['m']:.2f}\n")
    pool = np.concatenate([[F['d']], dc])  # for the null: u of each member against the others
    lt = (pool[None, :] < pool[:, None]).sum(1); eq = (pool[None, :] == pool[:, None]).sum(1) - 1
    upool = (lt + 0.5 * eq) / (len(pool) - 1)
    return out, upool


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--d', required=True); ap.add_argument('--perms', type=int, default=10000)
    a = ap.parse_args(); D = Path(a.d)
    work = list(csv.DictReader(open('data/defense8/working.tsv'), delimiter='\t'))
    irg_genes = {r['gene'] for r in csv.DictReader(open('data/defense8/irg_genes.tsv'), delimiter='\t')}
    by_sp = defaultdict(list); pos = defaultdict(set); genus = {}
    for r in work:
        by_sp[r['species']].append(r['assembly']); genus[r['species']] = r['genus']
        if r['irg'] == '1': pos[r['species']].add(r['assembly'])
    res, nulls = [], {}
    for sp in sorted(by_sp):
        o, up = species_readout(sp, by_sp[sp], pos[sp], irg_genes, D); o['genus'] = genus[sp]; res.append(o)
        if up is not None: nulls[sp] = up
        print({k: v for k, v in o.items() if not k.startswith('systems')}, flush=True)
    q = [r for r in res if r['status'] == 'qualifies']
    out = dict(species_total=len(res), qualifying=len(q), dropped={r['species']: r['status'] for r in res if r['status'] != 'qualifies'})
    if q:
        U = float(np.mean([r['u'] for r in q])); rng = np.random.default_rng(SEED); ge = 0
        ups = [nulls[r['species']] for r in q]
        for _ in range(a.perms):
            if np.mean([x[rng.integers(len(x))] for x in ups]) >= U: ge += 1
        p = (1 + ge) / (a.perms + 1)
        verdict = ('Underpowered' if len(q) < 5 else 'Hotspot supported' if U >= 0.75 and p < 0.01 else 'Not a hotspot' if U <= 0.60 else 'Inconclusive')
        loo = {}
        for g in sorted({r['genus'] for r in q}):
            rest = [r['u'] for r in q if r['genus'] != g]
            if rest: loo[g] = round(float(np.mean(rest)), 4)
        out.update(U=round(U, 4), p=p, verdict=verdict,
                   ratio_d=round(float(np.mean([r['irg_spot_d'] for r in q]) / max(1e-9, np.mean([r['control_d_mean'] for r in q]))), 3),
                   leave_one_genus_out_U=loo)
    else:
        out.update(U=None, p=None, verdict='Underpowered')
    out['species'] = res
    json.dump(out, open(R / 'readout.json', 'w'), indent=1, default=str)
    keys = ['species', 'genus', 'status', 'genomes', 'irg_pos', 'core_families', 'irg_spot_support', 'irg_spot_informative', 'irg_spot_d',
            'control_d_median', 'u', 'n_controls', 'widened', 'irg_pos_spot_defense_other_than_irg']
    with open(R / 'species.tsv', 'w') as fh:
        w = csv.DictWriter(fh, keys, delimiter='\t', extrasaction='ignore'); w.writeheader(); w.writerows(res)
    print(json.dumps({k: v for k, v in out.items() if k != 'species'}, indent=1, default=str))


if __name__ == '__main__':
    main()
