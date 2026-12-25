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
subprocess.run([sys.executable,'neighborhood.py'],check=True)
cat=read('data/full_sets/irg.tsv')
assert len(cat)==255 and len({r['genome'] for r in cat})==245
assert len({x['genus'] for x in cat})==119 and len({x['phylum'] for x in cat})==16
fam={x['genus']:x['family'] for x in cat}
genomes={x['genome'][3:] for x in cat}
full=read('neighborhood.tsv')
assert sum(x['locus'].split('|')[0] not in genomes for x in full)==11
assert all(fam[x['genus'][3:]]==x['family'][3:] for x in full)
assert len(r)==9 and len(json.load(open('results/defense8/locus.json'))['units'])==7
assert round(statistics.mean(float(x['u']) for x in r),3)==.874
assert round(json.load(open('results/defense8/readout.json'))['p'],4)==.0001
bounds=json.load(open('results/defense7/partner_precision.json'))['primary']['Q']['ci95']
assert [f'{v:.2f}' for v in bounds]==['0.30','1.60']
print('Catalogue, family mapping, pooled analyses, site ranks and secondary interval checked.')
subprocess.run([sys.executable,"sensitivity.py"],check=True)
subprocess.run([sys.executable, "check_evidence.py"], check=True)
review = subprocess.check_output([sys.executable, "paper/posthoc_review_checks.py"], text=True)
assert review.splitlines() == Path("paper/posthoc_review_checks.txt").read_text().splitlines()
print("Alternative control sets and species ranks by IRG type checked.")
