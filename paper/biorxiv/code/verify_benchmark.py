"""Audit output tables using a second AUROC calculation based on sorted controls."""
import bisect, functools, operator
import csv
import json
import math
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

root = Path(sys.argv[1] if len(sys.argv)>1 else 'results/defense8/benchmark')
def read(name):
    with (root/name).open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))

def check(actual, expected):
    if not math.isclose(float(actual),float(expected),abs_tol=1e-12):
        raise ValueError((actual,expected))

def auc(pos, neg):
    ordered=sorted(neg)
    return sum(bisect.bisect_left(ordered,x)+bisect.bisect_right(ordered,x)
               for x in pos)/(2*len(pos)*len(neg))

families=read('families.tsv')
records=[json.loads(x) for x in (root/'species.jsonl').read_text().splitlines()]
assert len(set((r[0],r[1]) for r in records))==len(records)==18
assert len(set((r['species'],r['masked'],r['family']) for r in families))==len(families)
for sp,mask,irg,*blocks in records:
    selected=[r for r in families if r['species']==sp and r['masked']==str(mask)]
    for j,block in enumerate(blocks[:3]):
        if j==2 and not mask: continue
        groups=[]
        for label in [0,1]:
            scores=defaultdict(list)
            for r in selected:
                if int(r['positive'])!=label: continue
                if j==2 and set(r['panel'].split(',')) & {'Cas','RM_Type_I','RM_Type_II','RM_Type_III'}: continue
                k=(r['flank1'],r['flank2']) if j else r['family']
                scores[k].append((float(r['neighbour']),float(r['hotspot'])))
            pairs=[tuple(functools.reduce(operator.add,col,0.0)/len(col) for col in zip(*v)) for v in scores.values()]
            assert block[label]==[len(pairs),sum(y>=.75 for x,y in pairs),
                                  sum(x>0 and y>=.75 for x,y in pairs)]
            groups.append(pairs)
        for i,fn in enumerate([lambda x,y:x,lambda x,y:y,lambda x,y:x+y]):
            check(block[2][i],auc(*[[fn(*p) for p in g] for g in reversed(groups)]))

summary=read('summary.tsv')
assert len(summary)==10
for row in summary:
    k={'family':3,'site':4,'site_excluding_RM_Cas':5}[row['unit']]
    subset=[r for r in records if str(r[1])==row['masked'] and
            (row['subset']=='all' or r[0].split()[1] in {'baumannii','dhakensis','hydrophila','veronii'})]
    for i,key in enumerate('controls control_high control_both positives positive_high positive_both'.split()):
        check(row[key],sum(r[k][i//3][i%3] for r in subset))
    for i,key in enumerate(['neighbour','hotspot','combined']):
        check(row[key],st.fmean(r[k][2][i] for r in subset))
    check(row['irg_mean'],st.fmean(r[2][1] for r in subset))
    loo=[st.fmean(r[k][2][1] for r in subset if r[0].split()[0]!=g)
         for g in {r[0].split()[0] for r in subset}]
    check(row['loo_low'],min(loo))
    check(row['loo_high'],max(loo))
print('Verified',len(families),'family rows, 18 species/mask records and 10 summaries.')

