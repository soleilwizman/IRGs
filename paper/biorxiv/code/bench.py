import os,sys,glob
from pathlib import Path
wd=Path.cwd()
os.chdir(os.environ.get("IRG_ROOT",Path.home()/"irg-evo2"))
sys.path.insert(0,str(Path.cwd()/'scripts'))
import csv, gzip, json, random, sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
from defense8_analyze import tag, defense_marks, CORE, MAXGAP, NEAR, SEED  # noqa: E402

D = Path('data/defense8/chimera'); R = Path('results/defense8')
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


def marks(D,a):
 ins=defaultdict(set);df=defaultdict(set);pl=set()
 for f in glob.glob(str(D/'df'/a/'*finder_genes.tsv')):
  for r in csv.DictReader(open(f),delimiter='\t'):
   g=a+'|'+r['hit_id'];ins[g].add('D'+r['sys_id']);df[g].add(r['type'])
 for f in glob.glob(str(D/'padloc'/a/'*_padloc.csv')):
  for r in csv.DictReader(open(f)):
   s=r['system']
   if s=='DMS_other' or s.startswith('PDC-'):continue
   g=a+'|'+r['target.name'];ins[g].add('P'+s+r['system.number']);pl.add(g)
 return ins,df,pl
def run(sp):
    print(sp,flush=True)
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
        return min(pg, key=lambda k: (-len(pg[k]), sorted(k)))

    ins={};df={};pl=set()
    for a in asms:
        x,y,z=marks(D,a);ins.update(x);df.update(y);pl.update(z)
    keys=list(spots);idx={k:i for i,k in enumerate(keys)}
    ar=np.zeros((4,n,len(keys)),dtype=np.int32)
    for j,a in enumerate(asms):
        for i,k in enumerate(keys):
            iv=spots[k].get(a)
            if iv is not None:ar[:,j,i]=1,bool(iv),len(iv),any(g in prim[a] for g in iv)
    sums=ar.sum(axis=1);ix={a:i for i,a in enumerate(asms)}
    irgset={g for g in irg_genes if g in pos_genes}
    key=spot_of(irgset);irgf={F_(g) for g in irgset}
    from functools import lru_cache
    @lru_cache(50000)
    def compute(i,exclude,bad):
        tot=sums-ar[:,exclude,:].sum(axis=1)
        nn=tot[0];den=nn.clip(1)
        if nn[i]<5:return None
        aa,m,d=tot[1:]/den
        good=nn>=.5*nn[i];good[i]=False
        for j in bad:good[j]=False
        for da,fac in [(.15,2),(.25,3)]:
            lo,hi=(0,fac) if m[i]<1 else (m[i]/fac,m[i]*fac)
            C=d[good & (abs(aa-aa[i])<=da)&(m>=lo)&(m<=hi)]
            if len(C)>=10:return u_of(d[i],C)
    def score(f,gs):
        k=spot_of(gs)
        if k not in idx or (f!='IRG' and k==key):return
        exc=tuple(sorted({ix[pos_genes[g][0]] for g in gs}))
        u=compute(idx[k],exc,tuple(sorted({idx[where[g]] for g in gs if g in where})))
        if u is None:return
        hits=[];ts=Counter()
        for x in gs:
            a,c,i=pos_genes[x];near=contigs[a][c][max(i-10,0):i+11]
            hits.append(any(y not in gs and y in ins and not ins.get(x,set()).intersection(ins[y]) for y in near))
            ts.update(df.get(x,()))
        w.writerow([sp,f,idx[k],len(exc),len(gs),len(gs&ins.keys()),len(gs&pl),ts.most_common(1)[0][0] if ts else '',max(ts.values(),default=0),u,np.mean(hits)])
    npos=len(pos[sp]);lo=max(1,(npos+1)//2);hi=max(2,2*npos)
    with open(wd/(tag(sp)+'.csv'),'w') as out:
        w=csv.writer(out);score('IRG',irgset)
        for f,c in copies.items():
            if f not in core and f not in irgf and lo<=len(c)<=hi:score(f,{g for a,g in members[f]})
    print(sp,compute.cache_info(),flush=True)
for sp in sorted(qual,key=lambda x:len(by_sp[x])):run(sp)
