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
