#!/usr/bin/env python
"""A11b (exploratory): per-family residue and Evo 2 percentile at the MAFFT column of Irga6 106;
P4 re-run without translation/housekeeping families; P4 on F06 alone. Existing fast-pass scores only."""
import csv, json, sys
from collections import Counter, defaultdict
import numpy as np
from scipy.stats import mannwhitneyu
sys.path.insert(0, 'scripts')
from analyze_full import certainty  # noqa
from build_panel import irg_keys  # noqa

NAMES = {'F01': 'EF-Tu', 'F02': 'CysN/EF-1a', 'F03': 'MnmE/HydF-like', 'F04': 'no hit', 'F05': 'YchF-like',
         'F06': 'IRG relative', 'F07': 'no hit', 'F08': 'no hit', 'F09': 'no hit', 'F10': 'Era',
         'F11': 'no hit', 'F12': 'FeoB', 'F13': 'ACIAD1443-like'}
genes = {g['name']: g for g in csv.DictReader(open('data/windows_full/genes.tsv'), delimiter='\t')}
fp = np.load('results/full/merged/fastpass.npz')
ctrl = list(csv.DictReader(open('data/r106/controls.tsv'), delimiter='\t'))

# IRG side, exactly as in P4: genus median of the per-gene percentile at res106
ki = irg_keys('data/align/full_irg.aln')
gi = defaultdict(list)
for nm, g in genes.items():
    if g['role'] != 'IRG': continue
    k = [i for i, (lab, _) in ki.get(g['protein_id'], {}).items() if lab == 'res106']
    if k: gi[g['genus']].append(certainty(fp, g)[1][k[0]])
xi = {k: float(np.median(v)) for k, v in gi.items()}

# control side: percentile at the residue in the MAFFT column of Irga6 106 (mafft106 = 0-based residue index)
for c in ctrl:
    c['pct'] = float(certainty(fp, genes[c['name']])[1][int(c['mafft106'])])
    c['fam_big'] = c['family'] if c['family'] in NAMES else 'F14+'

def p4(rows):
    gc = defaultdict(list)
    for r in rows: gc[r['genus']].append(r['pct'])
    xc = {k: float(np.median(v)) for k, v in gc.items()}
    out = dict(n_ctrl=len(rows), ctrl_genera=len(xc), irg_genera=len(xi),
               irg_median=round(float(np.median(list(xi.values()))), 1),
               ctrl_median=round(float(np.median(list(xc.values()))), 1) if xc else None)
    out['p_one_sided_irg_greater'] = float(mannwhitneyu(list(xi.values()), list(xc.values()), alternative='greater').pvalue) if len(xc) >= 3 else None
    return out

ro = {'q1_per_family': {}}
for f in sorted({c['fam_big'] for c in ctrl}):
    rows = [c for c in ctrl if c['fam_big'] == f]
    gc = defaultdict(list)
    for r in rows: gc[r['genus']].append(r['pct'])
    ro['q1_per_family'][f] = dict(name=NAMES.get(f, 'small families'), n=len(rows), genera=len(gc),
                                  residues=dict(Counter(r['aa_mafft106'] for r in rows).most_common()),
                                  acidic=sum(r['aa_mafft106'] in 'DE' for r in rows),
                                  pct_genus_median=round(float(np.median([np.median(v) for v in gc.values()])), 1))
ro['p4_all_controls_check'] = p4(ctrl)
ro['q2_without_F01_F02_F05'] = p4([c for c in ctrl if c['family'] not in ('F01', 'F02', 'F05')])
ro['q3_F06_only'] = p4([c for c in ctrl if c['family'] == 'F06'])
json.dump(ro, open('results/r106/explore_A11b.json', 'w'), indent=1)
print(json.dumps(ro, indent=1))
