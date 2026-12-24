"""Retrospective benchmark. Run from the IRG repository root with Python and NumPy.
Pass an optional output directory. See paper/benchmark.md for design and inputs.
"""
import csv, gzip, json, random, sys, functools
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from defense8_analyze import tag, defense_marks, CORE, MAXGAP, NEAR, SEED

dest = Path(sys.argv[1] if len(sys.argv)>1 else 'results/defense8/benchmark')
dest.mkdir(parents=True,exist_ok=True)
records = []
details = []
D = Path('data/defense8/chimera')
R = Path('results/defense8')
work = list(csv.DictReader(open('data/defense8/working.tsv'), delimiter='\t'))
irg_genes = {r['gene'] for r in csv.DictReader(open('data/defense8/irg_genes.tsv'), delimiter='\t')}
prim_out = json.load(open(R / 'readout.json'))
qual = {r['species'] for r in prim_out['species'] if r['status'] == 'qualifies'}
by_sp = defaultdict(list); pos = defaultdict(set); genus = {}
for r in work:
    by_sp[r['species']].append(r['assembly']); genus[r['species']] = r['genus']
    if r['irg'] == '1': pos[r['species']].add(r['assembly'])


def u_of(x, arr): arr = np.asarray(arr); return float(((arr < x).sum() + 0.5 * (arr == x).sum()) / len(arr))


assert len(qual)==9
for sp in sorted(qual):
    asms = by_sp[sp]; n = len(asms)
    print(sp, flush=True)
    fam = {}
    for l in gzip.open(D / 'pan' / f'{tag(sp)}_cluster.tsv.gz', 'rt'):
        rep, m = l.rstrip('\n').split('\t'); fam[m] = rep
    contigs, prim, types = {}, {}, {}
    for a in asms:
        if not all(any((D / folder / a).glob(pattern)) or
                   (folder=='padloc' and a=='GCF_048549195.1' and (D/folder/a/'done').exists())
                   for folder,pattern in
                   [('df','*defense_finder_genes.tsv'),('padloc','*_padloc.csv')]):
            raise FileNotFoundError(f"Missing annotation files for {a}")
        cs = defaultdict(list)
        for l in open(D / 'genes' / f'{a}.tsv'):
            f = l.rstrip('\n').split('\t'); cs[f[4]].append((int(f[5]), f[0]))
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
        # Resolve tied modal counts using both flanks, independent of set order.
        return min(pg, key=lambda k: (-len(pg[k]), sorted(k)))

    # Cache matched-site statistics by the excluded carrier set.
    stats0={}
    for k,p in spots.items():
        stats0[k]=(len(p),sum(bool(iv) for iv in p.values()),sum(map(len,p.values())),sum(any(g in prim[a] for g in iv) for a,iv in p.items()))
    @functools.lru_cache(6)
    def cached(excluded):
        stat={}
        for k,(l,b,m,d) in stats0.items():
            p=spots[k]
            for a in excluded:
                iv=p.get(a)
                if iv is None: continue
                l-=1;b-=bool(iv);m-=len(iv);d-=any(g in prim[a] for g in iv)
            if l: stat[k]=dict(n_inf=l,d=d/l,a=b/l,m=m/l)
        return stat
    def evaluate(gset, scored):
        """u of the focal spot (spot of gset) against matched controls, scoring genomes in `scored` only."""
        key = spot_of(gset)
        if key is None: return None
        table=cached(frozenset(set(asms)-set(scored)))
        measure=table.get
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
    key = base["key"]
    # B. rare accessory families in the same prevalence band as the IRG (genomes carrying it)
    k_irg = len(pos[sp]); lo_b, hi_b = max(1, -(-k_irg // 2)), max(2, 2 * k_irg)
    cand = sorted(f for f, c in copies.items() if f not in core and f not in irg_fams and lo_b <= len(c) <= hi_b)
    rng = random.Random(f'{SEED}:{sp}')
    is_def = lambda f: any(g in prim[a] for a, g in members[f])
    nondef = [f for f in cand if not is_def(f)]; deff = [f for f in cand if is_def(f)]

    def score(gs):
        carriers={pos_genes[g][0] for g in gs}
        e=evaluate(gs,[a for a in asms if a not in carriers])
        if not e: return
        masks=set().union(*(types[pos_genes[g][0]].get(g,set()) for g in gs))
        hits=[]
        for g in gs:
            a,c,i=pos_genes[g]; seq=contigs[a][c]
            hits.append(any(h not in gs and h in prim[a] and not masks.intersection(types[a][h]) for h in seq[max(0,i-10):i+11]))
        return (float(np.mean(hits)),e['u'],e['key'])
    # The original run removes DF calls in the panel and all PADLOC-only calls.
    panel=set('Gabija Septu Thoeris Zorya Kiwa Hachiman Druantia Shedu CBASS Retron BREX Cas RM_Type_I RM_Type_II RM_Type_III'.split())
    def labs(f): return {t[3:] for a,g in members[f] for t in types[a].get(g,()) if t.startswith('DF:')} & panel
    samples=[rng.sample(fs,min(200,len(fs))) for fs in [nondef,deff]]
    for masked in [False,True]:
        if masked:
            prim={a:{g for g in prim[a] if any(t.startswith('DF:') for t in types[a][g]) and not any(t[3:] in panel for t in types[a][g])} for a in asms}
            cached.cache_clear()
            stats0={k:(l,b,m,sum(any(g in prim[a] for g in iv) for a,iv in spots[k].items())) for k,(l,b,m,d) in stats0.items()}
            samples[1]=[f for f in deff if labs(f)]
        rows=[]
        for label,fs in enumerate(samples):
            for f in sorted(fs,key=lambda f:sorted(copies[f])):
                e=score({g for a,g in members[f]})
                if e and e[2]!=key:
                    rows.append((label,*e,labs(f)))
                    details.append([sp,masked,label,f,*sorted(e[2]),*e[:2],','.join(sorted(labs(f)))])
        def auc(x,y):
            if not x or not y:
                raise ValueError("Empty class for " + sp)
            return float(np.mean([(i>j)+0.5*(i==j) for i in x for j in y]))
        def metrics(rows,unique):
            groups=[]
            for lab in [0,1]:
                rr=[(x,y,k) for l,x,y,k,t in rows if l==lab]
                if unique:
                    d=defaultdict(list)
                    for x,y,k in rr:d[k].append((x,y))
                    rr=[(*np.mean(v,axis=0),k) for k,v in d.items()]
                groups.append(rr)
            return [[len(rr),sum(int(y>=.75) for x,y,k in rr),sum(int(x>0 and y>=.75) for x,y,k in rr)] for rr in groups]+[[auc(*[[fn(x,y) for x,y,k in rr] for rr in groups[::-1]]) for fn in [lambda x,y:x,lambda x,y:y,lambda x,y:x+y]]]
        records.append([sp,masked,score(irgset)[:2],metrics(rows,False),metrics(rows,True),metrics([r for r in rows if not r[4].intersection({'RM_Type_I','RM_Type_II','RM_Type_III','Cas'})],True) if masked else None,sorted(set().union(*(r[4] for r in rows)))] )


with (dest/'families.tsv').open('w') as out:
    w=csv.writer(out, delimiter='\t')
    w.writerow('species masked positive family flank1 flank2 neighbour hotspot panel'.split())
    w.writerows(details)
with (dest/'species.jsonl').open('w') as out:
    for r in records: print(json.dumps(r),file=out)

holdout={'baumannii','dhakensis','hydrophila','veronii'}
summary=[]
for masked in [False,True]:
    for subset in ['all','outside_pilot']:
        data=[r for r in records if r[1]==masked and (subset=='all' or r[0].split()[1] in holdout)]
        assert len(data)==(9 if subset=='all' else 4)
        for idx,unit in enumerate(['family','site','site_excluding_RM_Cas'],3):
            if not masked and idx==5: continue
            aucs=np.array([r[idx][2] for r in data],float)
            assert np.isfinite(aucs).all()
            genera=np.array([r[0].split()[0] for r in data])
            loo=[aucs[genera!=g,1].mean() for g in sorted(set(genera))]
            summary.append([masked,subset,unit,*np.sum([r[idx][:2] for r in data],axis=0).flatten(),
                            *aucs.mean(axis=0),min(loo),max(loo),np.mean([r[2][1] for r in data])])
with (dest/'summary.tsv').open('w') as out:
    w=csv.writer(out, delimiter='\t')
    w.writerow('masked subset unit controls control_high control_both positives positive_high positive_both neighbour hotspot combined loo_low loo_high irg_mean'.split())
    w.writerows(summary)

