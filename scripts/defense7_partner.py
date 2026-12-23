#!/usr/bin/env python
"""A19 R2a (docs/predictions_2026-12-23_function.md): do IRGs sit next to CRISPR-Cas (CR) and restriction-modification (RM)
systems more than next to other defense systems? Stage 1 primary loci and their matched genes, same defense calls.
Writes results/defense7/partner.json and partner_subtypes.tsv."""
import argparse, csv, glob, json
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

NEIGH, SEED = 10, 20261223
R = Path('results/defense7'); R.mkdir(parents=True, exist_ok=True)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--d', default='data/defense2/chimera'); ap.add_argument('--perms', type=int, default=10000)
    ap.add_argument('--boot', type=int, default=10000); a = ap.parse_args(); D = Path(a.d)
    genes, by_contig = {}, defaultdict(dict)
    for r in csv.DictReader(open(D / 'genes.tsv'), delimiter='\t'):
        r['idx'] = int(r['idx']); genes[r['gene']] = r; by_contig[(r['assembly'], r['contig'])][r['idx']] = r['gene']

    # per-gene labels under the primary definition (DF all; PADLOC minus DMS_other and PDC-*)
    lab = defaultdict(set); sub = defaultdict(set)
    for asm in {g['assembly'] for g in genes.values()}:
        for f in glob.glob(str(D / 'df' / asm / '*defense_finder_genes.tsv')):
            for r in csv.DictReader(open(f), delimiter='\t'):
                gid = f"{asm}|{r['hit_id']}"; lab[gid].add(('DF', r['type'])); sub[gid].add('DF:' + r['subtype'])
        for f in glob.glob(str(D / 'padloc' / asm / '*_padloc.csv')):
            for r in csv.DictReader(open(f)):
                s = r['system']
                if s == 'DMS_other' or s.startswith('PDC-'): continue
                gid = f"{asm}|{r['target.name']}"; lab[gid].add(('PL', s)); sub[gid].add('PL:' + s)

    def is_cr(t, s): return (t == 'DF' and s == 'Cas') or (t == 'PL' and s.startswith('cas_'))
    def is_rm(t, s, wide=False):
        if (t == 'DF' and s.startswith('RM_Type_')) or (t == 'PL' and s.startswith('RM_type_')): return True
        return wide and t == 'DF' and ('Type_IV' in s or s == 'McrBC')
    def classes(gid, reading='primary'):
        L = lab.get(gid)
        if not L: return set()
        wide = reading == 'rm_wide'
        cr = any(is_cr(*x) for x in L); rm = any(is_rm(*x, wide=wide) for x in L)
        other_lab = any(not is_cr(*x) and not is_rm(*x, wide=wide) for x in L)
        out = set()
        if cr: out.add('CR')
        if rm: out.add('RM')
        # primary reading: OTHER = a defense gene that is neither CR nor RM; union reading: any non-CR/RM label
        if (reading in ('primary', 'rm_wide') and not cr and not rm) or (reading == 'union' and other_lab): out.add('OTHER')
        return out | {'ANY'}

    def neigh(gid):
        g = genes[gid]; c = by_contig[(g['assembly'], g['contig'])]
        return [c[i] for i in range(g['idx'] - NEIGH, g['idx'] + NEIGH + 1) if i != g['idx'] and i in c]

    loci = [r for r in csv.DictReader(open('results/defense2/loci.tsv'), delimiter='\t')
            if int(r['n_reps_genus']) >= 5 and int(r['n_matched']) >= 3]
    mt = defaultdict(list)
    for r in csv.DictReader(open('results/defense2/matched.tsv'), delimiter='\t'): mt[r['irg_gene']].append(r['matched_gene'])
    gens = sorted({r['genus'] for r in loci}); gi = {g: i for i, g in enumerate(gens)}; G = len(gens)
    gidx = np.array([gi[r['genus']] for r in loci]); ng = np.bincount(gidx, minlength=G)

    def near(gid, reading):
        return set().union(*[classes(n, reading) for n in neigh(gid)]) if neigh(gid) else set()

    def table(reading):
        cls = ['CR', 'RM', 'OTHER', 'CRRM', 'ANY']
        foc = {c: [] for c in cls}; mat = {c: [] for c in cls}
        for r in loci:
            s = near(r['gene'], reading); ms = [near(x, reading) for x in mt[r['gene']]]
            for c in cls:
                f = (lambda z: bool(z & {'CR', 'RM'})) if c == 'CRRM' else (lambda z, c=c: c in z)
                foc[c].append(float(f(s))); mat[c].append(np.array([float(f(z)) for z in ms]))
        return foc, mat

    def genus_rates(f, m):
        f = np.asarray(f); ms = np.array([x.sum() for x in m]); mn = np.array([len(x) for x in m])
        ir = np.bincount(gidx, f, G) / ng
        nr = np.bincount(gidx, ms, G) / np.bincount(gidx, mn, G)
        return ir, nr

    rng_b = np.random.default_rng(SEED)
    W = np.stack([np.bincount(rng_b.integers(G, size=G), minlength=G) for _ in range(a.boot)])  # same resamples for all classes

    def R_w(ir, nr, w=None):
        if w is None: return ir.mean() / nr.mean() if nr.mean() > 0 else np.inf
        num, den = w @ ir, w @ nr
        with np.errstate(divide='ignore', invalid='ignore'): return np.where(den > 0, num / den, np.inf)

    def perm_p(f, m, Robs, seed=SEED):
        f = np.asarray(f); L = np.array([len(x) + 1 for x in m]); mx = L.max()
        pad = np.zeros((len(f), mx)); pad[:, 0] = f
        for i, x in enumerate(m): pad[i, 1:len(x) + 1] = x
        tot = pad.sum(1); rng = np.random.default_rng(seed); ge = 0
        for _ in range(a.perms):
            j = np.floor(rng.random(len(f)) * L).astype(int); fv = pad[np.arange(len(f)), j]
            ir = np.bincount(gidx, fv, G) / ng; nr = np.bincount(gidx, tot - fv, G) / np.bincount(gidx, L - 1, G)
            if nr.mean() > 0 and ir.mean() / nr.mean() >= Robs: ge += 1
        return (1 + ge) / (a.perms + 1)

    def readout(reading, with_p=True):
        foc, mat = table(reading); out = {}
        Rb = {}
        for c in foc:
            ir, nr = genus_rates(foc[c], mat[c]); Ro = R_w(ir, nr); Rb[c] = R_w(ir, nr, W)
            lo, hi = np.percentile(Rb[c], [2.5, 97.5])
            out[c] = dict(irg_rate=round(float(ir.mean()), 4), null_rate=round(float(nr.mean()), 4), R=round(float(Ro), 3),
                          ci95=[round(float(lo), 3), round(float(hi), 3)], irg_loci_with=int(sum(foc[c])),
                          genera_with=int(len({loci[i]['genus'] for i, v in enumerate(foc[c]) if v})),
                          matched_with=int(sum(x.sum() for x in mat[c])), n_matched=int(sum(len(x) for x in mat[c])))
            if with_p: out[c]['p_perm'] = perm_p(foc[c], mat[c], Ro)
        q_obs = out['CRRM']['R'] / out['OTHER']['R'] if out['OTHER']['R'] > 0 else np.inf
        with np.errstate(divide='ignore', invalid='ignore'): qb = Rb['CRRM'] / Rb['OTHER']
        qb = qb[np.isfinite(qb)]
        lo, hi = np.percentile(qb, [2.5, 97.5])
        verdict = ('Supports the proposed partners' if q_obs >= 1.5 and lo > 1 else 'Against' if q_obs <= 0.67 and hi < 1 else 'Not distinguished')
        out['Q'] = dict(Q=round(float(q_obs), 3), ci95=[round(float(lo), 3), round(float(hi), 3)], n_boot_finite=int(len(qb)), verdict=verdict)
        # descriptive: Q for CR alone and RM alone
        for c in ('CR', 'RM'):
            with np.errstate(divide='ignore', invalid='ignore'): qq = Rb[c] / Rb['OTHER']
            qq = qq[np.isfinite(qq)]; l2, h2 = np.percentile(qq, [2.5, 97.5])
            out[f'Q_{c}_vs_OTHER'] = dict(Q=round(out[c]['R'] / out['OTHER']['R'], 3), ci95=[round(float(l2), 3), round(float(h2), 3)])
        return out

    res = dict(n_loci=len(loci), n_genera=G, primary=readout('primary'),
               sensitivity=dict(union_other=readout('union', with_p=False), rm_incl_type_iv=readout('rm_wide', with_p=False)))
    # check: ANY must reproduce Stage 1 Bar 1
    s1 = json.load(open('results/defense2/readout.json'))['bar1']
    res['check_any_vs_stage1'] = dict(stage1_R=s1['R'], here_R=res['primary']['ANY']['R'], stage1_loci=s1['n_loci'], here_loci=len(loci))

    # subtypes near IRGs (CR and RM), counted by loci and genera
    cnt_l, cnt_g = Counter(), defaultdict(set)
    for r in loci:
        seen = set()
        for n in neigh(r['gene']):
            for (t, s) in lab.get(n, ()):
                if is_cr(t, s) or is_rm(t, s):
                    for st in sub[n]: seen.add(st)
        for st in seen: cnt_l[st] += 1; cnt_g[st].add(r['genus'])
    with open(R / 'partner_subtypes.tsv', 'w') as fh:
        fh.write('label\tirg_loci\tgenera\n')
        for st, n in cnt_l.most_common(): fh.write(f'{st}\t{n}\t{len(cnt_g[st])}\n')
    # which classes co-occur at IRG loci with any defense
    combo = Counter()
    for r in loci:
        s = near(r['gene'], 'primary') - {'ANY'}
        if s: combo['+'.join(sorted(s))] += 1
    res['irg_loci_class_combos'] = dict(combo)
    json.dump(res, open(R / 'partner.json', 'w'), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
