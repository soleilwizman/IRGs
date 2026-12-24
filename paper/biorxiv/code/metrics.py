import csv,json,glob,numpy as np
from pathlib import Path
rows=[json.loads(l) for l in open('species.jsonl') if json.loads(l)[1]]
auc=np.array([r[4][2] for r in rows])
g=np.array([r[0].split()[0] for r in rows])
print(auc,auc.mean(0),sum(auc[:,1]>auc[:,0]))
for a in [auc[:,1]-auc[:,0],auc[:,2]-auc[:,1],auc[:,2]-auc[:,0],np.array([r[2][1] for r in rows])]:
 print(a.mean(),[round(float(a[g!=i].mean()),4) for i in sorted(set(g))])
for j in (1,2):
 for idx in [list(range(9))]+[np.where(g!=i)[0] for i in sorted(set(g))]:
  t=np.array([r[4][:2] for r in rows])[idx].sum(0); print(j,t[:,j]/t[:,0],(t[1,j]/t[1,0])/(t[0,j]/t[0,0]))
print('counts',sum(r[4][1][0] for r in rows))
pairs=[]
for fn in sorted(glob.glob('pair_*.csv')):
 sites={}
 for sp,k,u,v,d,e,m,n in csv.reader(open(fn)):
  sites.setdefault(k,[]).append([.5+.5*np.sign(float(a)-float(b)) for a,b in [(u,v),(d,e),(m,n)]])
 pairs.append([sp,len(sites),sum(map(len,sites.values())),*np.mean([np.mean(x,axis=0) for x in sites.values()],0)])
if pairs:
 print(np.sum(np.array(pairs,dtype=object)[:,1:3],0),np.mean(np.array(pairs,dtype=object)[:,3:],0))
 with open('matched.csv','w') as f:
  w=csv.writer(f);w.writerow(['species','sites','pairs','hotspot','unmasked','masked']);w.writerows(pairs)
