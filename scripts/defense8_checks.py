#!/usr/bin/env python
"""A20 checks (post hoc, labelled as such; the pre-registered readout is defense8_analyze.py):
A. Misclassification: in IRG- genomes with defense at the IRG spot, does the interval hold an IRG fragment
   (any IIGP hit >= 20 bits, or a member of an IRG's pangenome family)? Re-score U with those genomes removed.
B. Rare-gene spots: is the IRG spot more defense-rich than spots of other equally rare accessory gene families,
   scored the same way (spot = modal flanking core pair; d in genomes lacking the family; same matched controls)?
   Positive control: rare defense families. Writes results/defense8/checks.json."""
import csv, gzip, json, random, sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
from defense8_analyze import tag, defense_marks, CORE, MAXGAP, NEAR, SEED  # noqa: E402

D = Path(sys.argv[1]); R = Path('results/defense8')
work = list(csv.DictReader(open('data/defense8/working.tsv'), delimiter='\t'))
irg_genes = {r['gene'] for r in csv.DictReader(open('data/defense8/irg_genes.tsv'), delimiter='\t')}
iigp = {}
for l in open('data/defense8/iigp_all.tsv'):
    g, s = l.split(); iigp[g] = max(iigp.get(g, 0), float(s))
prim_out = json.load(open(R / 'readout.json'))
qual = {r['species'] for r in prim_out['species'] if r['status'] == 'qualifies'}
by_sp = defaultdict(list); pos = defaultdict(set); genus = {}
for r in work:
    by_sp[r['species']].append(r['assembly']); genus[r['species']] = r['genus']
    if r['irg'] == '1': pos[r['species']].add(r['assembly'])


def u_of(x, arr): arr = np.asarray(arr); return float(((arr < x).sum() + 0.5 * (arr == x).sum()) / len(arr))


out = {}
for sp in sorted(qual):
    asms = by_sp[sp]; n = len(asms)
    fam = {}
    for l in gzip.open(D / 'pan' / f'{tag(sp)}_cluster.tsv.gz', 'rt'):
        rep, m = l.rstrip('\n').split('\t'); fam[m] = rep
    contigs, prim, types, glen = {}, {}, {}, {}
    for a in asms:
        cs = defaultdict(list)
        for l in open(D / 'genes' / f'{a}.tsv'):
            f = l.rstrip('\n').split('\t'); cs[f[4]].append((int(f[5]), f[0])); glen[f[0]] = int(f[10])
        contigs[a] = {c: [g for _, g in sorted(v)] for c, v in cs.items()}
        prim[a], types[a] = defense_marks(D, a)
    F_ = lambda g: fam.get(g, g)
    copies = defaultdict(Counter); members = defaultdict(list)
    for a in asms:
        for genes in contigs[a].values():
            for g in genes: copies[F_(g)][a] += 1; members[F_(g)].append((a, g))
    core = {f for f, c in copies.items() if len(c) >= CORE * n and sum(1 for v in c.values() if v == 1) >= CORE * n}
    single = lambda a, g: copies[F_(g)][a] == 1
    spots = defaultdict(dict); where = {}
    for a in asms:
        for cname, genes in contigs[a].items():
            ci = [i for i, g in enumerate(genes) if F_(g) in core]
            for i, j in zip(ci, ci[1:]):
                gi, gj = genes[i], genes[j]
                if F_(gi) == F_(gj) or not (single(a, gi) and single(a, gj)) or j - i - 1 > MAXGAP: continue
                k = frozenset((F_(gi), F_(gj))); spots[k][a] = genes[i + 1:j]
                for g in genes[i + 1:j]: where[g] = k
    pos_genes = {}
    for a in asms:
        for cname, genes in contigs[a].items():
            for i, g in enumerate(genes): pos_genes[g] = (a, cname, i)

    def spot_of(gset):
        pg = defaultdict(set)
        for g in gset:
            a, c, i = pos_genes[g]; genes = contigs[a][c]
            L = next((genes[k] for k in range(i - 1, max(-1, i - 1 - NEAR), -1) if F_(genes[k]) in core), None)
            Rr = next((genes[k] for k in range(i + 1, min(len(genes), i + 1 + NEAR)) if F_(genes[k]) in core), None)
            if L and Rr and single(a, L) and single(a, Rr) and F_(L) != F_(Rr): pg[frozenset((F_(L), F_(Rr)))].add(a)
        if not pg: return None
        return max(pg, key=lambda k: (len(pg[k]), [-ord(ch) for ch in min(pg[k])]))

    def evaluate(gset, scored):
        """u of the focal spot (spot of gset) against matched controls, scoring genomes in `scored` only."""
        key = spot_of(gset)
        if key is None: return None
        def measure(k):
            per = spots.get(k, {}); inf = [a for a in scored if a in per]
            if not inf: return None
            return dict(n_inf=len(inf), d=float(np.mean([any(g in prim[a] for g in per[a]) for a in inf])),
                        a=float(np.mean([len(per[a]) > 0 for a in inf])), m=float(np.mean([len(per[a]) for a in inf])))
        F = measure(key)
        if F is None or F['n_inf'] < 5: return None
        bad = {where[g] for g in gset if g in where}
        stats = [v for k, v in ((k, measure(k)) for k in spots if k != key and k not in bad) if v and v['n_inf'] >= 0.5 * F['n_inf']]
        for da, fac, cap in ((0.15, 2, 2), (0.25, 3, 3)):
            lo, hi = (0, cap) if F['m'] < 1 else (F['m'] / fac, F['m'] * fac)
            C = [v['d'] for v in stats if abs(v['a'] - F['a']) <= da and lo <= v['m'] <= hi]
            if len(C) >= 10: break
        if len(C) < 10: return None
        return dict(key=key, u=u_of(F['d'], C), d=F['d'], n_inf=F['n_inf'])

    neg = [a for a in asms if a not in pos[sp]]
    irgset = {g for a in pos[sp] for genes in contigs[a].values() for g in genes if g in irg_genes}
    base = evaluate(irgset, neg)
    irg_fams = {F_(g) for g in irgset}
    # A. misclassification at the IRG spot
    key = base['key']; per = spots[key]; flagged, rows = [], []
    for a in neg:
        if a not in per: continue
        iv = per[a]; dg = [g for g in iv if g in prim[a]]
        if not dg: continue
        frag = [g for g in iv if iigp.get(g, 0) >= 20 or F_(g) in irg_fams]
        rows.append(dict(genome=a, n_genes=len(iv), defense=sorted(set().union(*[types[a][g] for g in dg])),
                         irg_fragment=[(g, glen[g], iigp.get(g)) for g in frag]))
        if frag: flagged.append(a)
    sensA = evaluate(irgset, [a for a in neg if a not in flagged]) if flagged else base
    # B. rare accessory families in the same prevalence band as the IRG (genomes carrying it)
    k_irg = len(pos[sp]); lo_b, hi_b = max(1, -(-k_irg // 2)), max(2, 2 * k_irg)
    cand = sorted(f for f, c in copies.items() if f not in core and f not in irg_fams and lo_b <= len(c) <= hi_b)
    rng = random.Random(f'{SEED}:{sp}')
    is_def = lambda f: any(g in prim[a] for a, g in members[f])
    nondef = [f for f in cand if not is_def(f)]; deff = [f for f in cand if is_def(f)]
    def scores(fs, cap=200):
        res = []
        for f in rng.sample(fs, min(cap, len(fs))):
            gs = {g for a, g in members[f]}; carriers = {a for a, g in members[f]}
            e = evaluate(gs, [a for a in asms if a not in carriers])
            if e and e['key'] != key: res.append(e['u'])
        return res
    uB, uD = scores(nondef), scores(deff)
    out[sp] = dict(genus=genus[sp], irg_u=base['u'], irg_d=base['d'], informative=base['n_inf'],
                   A=dict(defense_genomes=len(rows), with_irg_fragment=len(flagged), u_without=sensA['u'] if sensA else None, rows=rows[:12]),
                   B=dict(band=[lo_b, hi_b], rare_nondefense_scored=len(uB), irg_percentile_among_rare=u_of(base['u'], uB) if uB else None,
                          rare_u_median=float(np.median(uB)) if uB else None, rare_u_mean=float(np.mean(uB)) if uB else None,
                          rare_u_ge_irg=float(np.mean(np.array(uB) >= base['u'])) if uB else None),
                   positive_control=dict(rare_defense_scored=len(uD), u_median=float(np.median(uD)) if uD else None,
                                         u_mean=float(np.mean(uD)) if uD else None),
                   _uB=uB)
    print(sp, {k: v for k, v in out[sp].items() if k not in ('_uB',) and k != 'A'}, 'A:', {k: v for k, v in out[sp]['A'].items() if k != 'rows'}, flush=True)

# combined
sps = [s for s in out if out[s]['_uB']]
V = float(np.mean([out[s]['B']['irg_percentile_among_rare'] for s in sps]))
rng = np.random.default_rng(SEED); ge = 0
pools = [np.array([out[s]['irg_u']] + out[s]['_uB']) for s in sps]
def pct(pool, j): x = pool[j]; rest = np.delete(pool, j); return ((rest < x).sum() + 0.5 * (rest == x).sum()) / len(rest)
for _ in range(10000):
    if np.mean([pct(p, rng.integers(len(p))) for p in pools]) >= V: ge += 1
UA = float(np.mean([out[s]['A']['u_without'] for s in out if out[s]['A']['u_without'] is not None]))
summary = dict(note='post hoc checks, not pre-registered', A_U_without_fragment_genomes=UA,
               A_species_with_fragments={s: out[s]['A']['with_irg_fragment'] for s in out},
               B_V_irg_percentile_among_rare_gene_spots=V, B_p=(1 + ge) / 10001, B_species=len(sps),
               rare_nondefense_u_mean_by_species={s: out[s]['B']['rare_u_mean'] for s in out},
               positive_control_rare_defense_u_mean={s: out[s]['positive_control']['u_mean'] for s in out})
for s in out: out[s].pop('_uB')
json.dump(dict(summary=summary, species=out), open(R / 'checks.json', 'w'), indent=1, default=str)
print(json.dumps(summary, indent=1, default=str))
