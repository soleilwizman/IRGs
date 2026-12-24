from pathlib import Path
import csv,json,statistics,subprocess,sys
subprocess.run([sys.executable,'verify_benchmark.py','.'],check=True)
subprocess.run([sys.executable,'metrics.py'],check=True)
rows=[json.loads(l) for l in open('species.jsonl') if json.loads(l)[1]]
read=lambda f:list(csv.DictReader(open(f),delimiter='\t'))
z=read('families.tsv')
v=[]
for sp,mask,irg,*_ in rows:
 by={}
 for r in z:
  if r['species']==sp and r['masked']=='True':
   by.setdefault((r['positive'],r['flank1'],r['flank2']),[]).append(float(r['hotspot'])+float(r['neighbour']))
 vals=[[statistics.mean(b) for k,b in by.items() if k[0]==str(j)] for j in (0,1)]
 v.append([sp,*irg,*[statistics.mean(.5 if abs(a-sum(irg))<1e-12 else float(sum(irg)>a) for a in g) for g in vals]])
with open('ranks.csv','w') as f:
 w=csv.writer(f);w.writerow(['species','masked_proximity','masked_hotspot','combined_vs_controls','combined_vs_annotated']);w.writerows(v)
for i in range(1,5):print('IRG mean column',i,statistics.mean(x[i] for x in v))
r=[x for x in read('species.tsv') if x['status']=='qualifies']
assert sum(int(x['irg_spot_informative']) for x in r)==1210
assert sum(round(int(x['irg_spot_informative'])*float(x['irg_spot_d'])) for x in r)==215
p=list(csv.DictReader(open('matched.csv')))
assert sum(int(x['pairs']) for x in p)==2746 and sum(int(x['sites']) for x in p)==194
assert round(statistics.mean(float(x['masked']) for x in p),3)==.504
print('Table 1 totals and matched comparison checked.')
avail=[int(r['avail']) for r in read('results/defense5/loci.tsv') if int(r['n_matched'])>=3]
assert len(avail)==28 and statistics.median(avail)==4.5
bounds=json.load(open('results/defense7/partner_precision.json'))['primary']['Q']['ci95']
assert [f'{v:.2f}' for v in bounds]==['0.30','1.60']
print('Held-out median and partner interval verified',statistics.median(avail),bounds)
