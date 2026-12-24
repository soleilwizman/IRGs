from benchlib import *
classes='Cas RM_Type_I RM_Type_II RM_Type_III BREX Druantia Shedu CBASS Septu Hachiman Kiwa Gabija Thoeris Zorya Retron'.split()
def run(sp):
 data=list(csv.reader(open(wd/(tag(sp)+'.csv'))))
 p={r[1]:r for r in data if r[7] in classes and float(r[8])*2>=float(r[4])}
 sites={r[2] for r in p.values()}
 c={r[1]:r for r in data if r[2] in sites and r[1]!='IRG' and int(r[5])==0}
 keep=p.keys()|c.keys()
 groups=defaultdict(lambda:defaultdict(set));sel=set()
 for l in gzip.open(D/'pan'/f'{tag(sp)}_cluster.tsv.gz','rt'):
  rep,m=l.rstrip().split('\t')
  if rep in keep:groups[rep][m.split('|')[0]].add(m);sel.add(m)
 for f in keep:
  if not groups[f]:groups[f][f.split('|')[0]].add(f);sel.add(f)
  assert len(groups[f])==int((p.get(f) or c[f])[3])
 neg=defaultdict(list)
 for f,r in c.items():neg[(r[2],frozenset(groups[f]))].append(f)
 pairs=[(f,h) for f,r in p.items() for h in neg[(r[2],frozenset(groups[f]))]]
 needed={a for f,h in pairs for a in groups[f]}
 loc={};ins={}
 for a in needed:
  ins.update(marks(D,a)[0])
  ct=defaultdict(list)
  for l in open(D/'genes'/(a+'.tsv')):
   r=l.split('\t');ct[r[4]].append((int(r[5]),r[0]))
  for lst in ct.values():
   gs=[g for _,g in sorted(lst)]
   for i,g in enumerate(gs):
    if g in sel:loc[g]=set(gs[max(0,i-10):i+11])&ins.keys()
 with open(wd/('pair_'+tag(sp)+'.csv'),'w') as file:
  for f,h in pairs:
   masked=set().union(*(ins.get(g,set()) for gs in groups[f].values() for g in gs))
   def d(k):return np.mean([any(not masked.intersection(ins[y]) for y in loc[x]-gs) for gs in groups[k].values() for x in gs])
   csv.writer(file).writerow([sp,p[f][2],float(p[f][9]),float(c[h][9]),float(p[f][10]),float(c[h][10]),d(f),d(h)])
 print(sp,len(pairs),flush=True)
for sp in sorted(qual,key=lambda x:len(by_sp[x])):run(sp)
