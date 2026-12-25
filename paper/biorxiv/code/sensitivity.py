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


results=[bar1(json.load(open(f'match{i}.json')), 'family') for i in (0,1)]
expected=['244 IRGs, 69 groups by family: 19.4% vs 8.1%, R = 2.40, p = 0.0004',
          '223 IRGs, 69 groups by family: 17.8% vs 7.8%, R = 2.28, p = 0.0014']
print(*results,sep='\n')
assert results==expected
