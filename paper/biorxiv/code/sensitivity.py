# Recompute family-weighted sensitivity tests from exported binary linkage indicators.
import json
import numpy as np
SEED, PERMS = 20261223, 10000

def bar1(rows, key):
    gens = sorted({r[key] for r in rows}); gi = {g: i for i, g in enumerate(gens)}; G = len(gens)
    arrs = [np.array([r['f']] + r['mv'], float) for r in rows]; gidx = np.array([gi[r[key]] for r in rows])
    tot = np.array([x.sum() for x in arrs]); ln = np.array([len(x) for x in arrs])
    cnt = np.bincount(gidx, None, G)
    def R(fv):
        ir = (np.bincount(gidx, fv, G) / cnt).mean(); nr = (np.bincount(gidx, tot - fv, G) / np.bincount(gidx, ln - 1, G)).mean()
        return ir / nr, ir, nr
    obs, ir, nr = R(np.array([x[0] for x in arrs])); rng = np.random.default_rng(SEED)
    offs = np.concatenate([[0], np.cumsum(ln)[:-1]]); flat = np.concatenate(arrs)
    ge = sum(R(flat[offs + (rng.random(len(arrs)) * ln).astype(int)])[0] >= obs - 1e-12 for _ in range(PERMS))
    return f'{len(rows)} IRGs, {G} groups by {key}: {ir:.1%} vs {nr:.1%}, R = {obs:.2f}, p = {(1 + ge) / (PERMS + 1):.4f}'


def rare():
    data=json.load(open('rare.json'))
    gens=[r[0] for r in data]
    groups=[r[1] for r in data]
    loci={r[0]:r[2] for r in data}
    comp={r[0]:r[3] for r in data}
    key='family'
    names_g = sorted(set(groups)); gi = np.array([names_g.index(x) for x in groups])
    pooled = [np.array(loci[g] + comp[g], float) for g in gens]
    ni = np.array([len(loci[g]) for g in gens]); nc = np.array([len(comp[g]) for g in gens]); tot = np.array([v.sum() for v in pooled])
    def R(s):
        ir = (np.bincount(gi, s) / np.bincount(gi, ni)).mean(); cr = (np.bincount(gi, tot - s) / np.bincount(gi, nc)).mean()
        return ir / cr, ir, cr
    obs, ir, cr = R(np.array([sum(loci[g]) for g in gens], float)); rng = np.random.default_rng(SEED)
    ge = sum(R(np.array([rng.permutation(v)[:k].sum() for v, k in zip(pooled, ni)]))[0] >= obs - 1e-12 for _ in range(PERMS))
    return f'{ni.sum()} IRGs vs {nc.sum()} other rare GTPases, {len(names_g)} groups by {key}: {ir:.1%} vs {cr:.1%}, R = {obs:.2f}, p = {(1 + ge) / (PERMS + 1):.4f}'



results=[bar1(json.load(open(f'match{i}.json')), 'family') for i in (0,1)]+[rare()]
expected=['244 IRGs, 69 groups by family: 19.4% vs 8.1%, R = 2.40, p = 0.0004',
          '223 IRGs, 69 groups by family: 17.8% vs 7.8%, R = 2.28, p = 0.0014',
          '224 IRGs vs 2271 other rare GTPases, 61 groups by family: 14.3% vs 8.9%, R = 1.61, p = 0.0558']
print(*results,sep='\n')
assert results==expected
