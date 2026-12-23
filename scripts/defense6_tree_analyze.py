"""A18 P readout. 'constraint' prints the constraint tree; no argument writes results/defense6/tree_readout.json."""
import csv, json, random, re, sys
from collections import Counter
from io import StringIO
from pathlib import Path
import numpy as np
from Bio import Phylo
SEED = 20261223; R = Path('results/defense6'); IQ = R / 'iq'
lab = {r['id']: r for r in csv.DictReader(open('data/defense6/labels.tsv'), delimiter='\t')}
L = {k: v['label'] for k, v in lab.items()}
BAC = {'BIRG', 'PARTNER'}


def fitch(tree, states):
    cost = 0
    def rec(cl):
        nonlocal cost
        if cl.is_terminal(): return {states[cl.name]}
        ch = [rec(c) for c in cl.clades]; cnt = Counter(s for S in ch for s in S); mx = max(cnt.values())
        cost += len(ch) - mx
        return {s for s, c in cnt.items() if c == mx}
    rec(tree.root); return cost


def support(cl):
    """IQ-TREE labels internal nodes 'SH-aLRT/UFBoot'."""
    s = cl.name if cl.name else (str(cl.confidence) if cl.confidence is not None else '')
    m = re.match(r'^([\d.]+)/([\d.]+)$', s or '')
    return (float(m.group(1)), float(m.group(2))) if m else (None, None)


def rooted(path):
    t = Phylo.read(path, 'newick'); tips = {x.name: x for x in t.get_terminals()}
    ef = [tips[k] for k in tips if L[k] == 'EFTU']
    try:
        t.root_with_outgroup(ef); how = 'EFTU clade'
    except ValueError:
        t.root_with_outgroup(ef[0]); how = f'first EFTU tip (EFTU not monophyletic)'
    return t, how


def mono(t, names):
    ca = t.common_ancestor([x for x in t.get_terminals() if x.name in names])
    inside = {x.name for x in ca.get_terminals()}
    return ca, inside, Counter(L[n] for n in inside - set(names))


def p2_direction(t):
    euk = {k for k in L if L[k] == 'EUK_IRG'}; bac = {k for k in L if L[k] in BAC}
    top, _, _ = mono(t, euk | bac)
    sides = [({x.name for x in c.get_terminals()}) for c in top.clades]
    nb = [len(s & bac) for s in sides]; ne = [len(s & euk) for s in sides]
    if sum(1 for x in nb if x > 0) >= 2 and any(ne):
        d = 'NESTED-IN-ML-TREE'
    elif any(x == 0 for x in nb) and all(ne[i] == 0 for i in range(len(sides)) if nb[i] > 0):
        d = 'OUTSIDE-ALL-BACTERIAL'
    else:
        d = 'OTHER'
    ca_e, in_e, intr_e = mono(t, euk)
    path = t.get_path(ca_e); parent = path[-2] if len(path) >= 2 else t.root
    sis = [c for c in parent.clades if c is not ca_e]
    sis_tips = [x.name for c in sis for x in c.get_terminals()]
    return dict(direction=d, top_children_bacterial=nb, top_children_eukaryotic=ne,
                euk_irg_monophyletic=not intr_e, euk_irg_clade_intruders=dict(intr_e), euk_irg_clade_support=support(ca_e),
                sister_of_euk_clade=dict(Counter(L[n] for n in sis_tips)), sister_n=len(sis_tips),
                sister_support=[support(c) for c in sis], parent_support=support(parent), sister_ids=sorted(sis_tips))


def main():
    if sys.argv[1:] == ['constraint']:
        bac = sorted(k for k in L if L[k] in BAC); rest = sorted(k for k in L if L[k] not in BAC)
        print(f"(({','.join(bac)}),{','.join(rest)});"); return
    out = {}
    t, how = rooted(IQ / 'main.treefile'); out['rooting'] = how
    out['best_model'] = re.search(r'Best-fit model according to BIC: (\S+)', open(IQ / 'main.iqtree').read()).group(1)
    out['n_tips'] = dict(Counter(L[x.name] for x in t.get_terminals()))
    aln = [l for l in open('data/defense6/gdom.trim.afa') if not l.startswith('>')]
    # P1: all IRGs (partners allowed) one group apart from other families
    irg = {k for k in L if L[k] in ('BIRG', 'EUK_IRG')}
    ca, inside, intr = mono(t, irg)
    sh, uf = support(ca)
    ok = not intr
    out['P1'] = dict(clade_size=len(inside), other_families_inside=dict(intr), partners_inside=sum(1 for n in inside if L[n] == 'PARTNER'),
                     sh_alrt=sh, ufboot=uf, verdict='SUPPORTED' if ok and uf is not None and uf >= 95 else ('MONOPHYLETIC, UFBoot < 95' if ok else 'NOT MONOPHYLETIC'))
    # P2
    d = p2_direction(t)
    au = open(IQ / 'au.iqtree').read()
    tab = au.split('USER TREES')[1]
    lines = [l for l in tab.split('\n') if re.match(r'^\s+[12]\s', l)]
    def parse(l):
        x = l.split(); return dict(tree=int(x[0]), logL=float(x[1]), deltaL=float(x[2]), p_AU=float(x[-2]) if x[-1] in '+-' else float(x[-1]), raw=l.strip())
    trees = [parse(l) for l in lines]
    p_au = trees[1]['p_AU'] if len(trees) > 1 else None
    if d['direction'] == 'NESTED-IN-ML-TREE' and p_au is not None and p_au < 0.05: v = 'NESTED'
    elif d['direction'] == 'OUTSIDE-ALL-BACTERIAL': v = 'SISTER'
    else: v = 'UNRESOLVED'
    ft, _ = rooted(IQ / 'fasttree_untrimmed.tre'); dft = p2_direction(ft)
    sis_meta = Counter(lab[n]['source_id'].split('|')[0] if L[n] in BAC else L[n] for n in d['sister_ids'])
    out['P2'] = dict(ml=d, au_table=trees, au_p_constraint=p_au, verdict=v,
                     fasttree_untrimmed=dict(direction=dft['direction'], sister_of_euk_clade=dft['sister_of_euk_clade'], sister_n=dft['sister_n']))
    # P3: defense parsimony on the 226 scored bacterial IRGs
    s1 = {r['gene']: r for r in csv.DictReader(open('results/defense2/loci.tsv'), delimiter='\t')}
    src = {k: lab[k]['source_id'] for k in L if L[k] == 'BIRG'}
    keep = {k for k, g in src.items() if g in s1}
    sub, _ = rooted(IQ / 'main.treefile')
    for x in list(sub.get_terminals()):
        if x.name not in keep: sub.prune(x)
    st = {k: s1[src[k]]['irg_def'] == 'True' for k in keep}
    obs = fitch(sub, st); rng = random.Random(SEED); names = sorted(keep); vals = [st[n] for n in names]; le = 0; null = []
    for _ in range(1000):
        v2 = vals[:]; rng.shuffle(v2); c = fitch(sub, dict(zip(names, v2))); null.append(c); le += c <= obs
    p = (1 + le) / 1001
    out['P3'] = dict(tips=len(keep), with_def=sum(vals), observed_steps=obs, null_median=float(np.median(null)), p=round(p, 4),
                     verdict='CLADE-ASSOCIATED' if p < 0.05 else 'NOT CLADE-ASSOCIATED')
    # where do defense-linked IRGs sit relative to the eukaryotic IRGs' sister group
    sis_bac = [n for n in d['sister_ids'] if n in keep]
    out['P2']['sister_scored_with_defense'] = f"{sum(st[n] for n in sis_bac)}/{len(sis_bac)}"
    json.dump(out, open(R / 'tree_readout.json', 'w'), indent=1, default=str)
    print(json.dumps({k: (v if k != 'P2' else {kk: vv for kk, vv in v.items() if kk != 'ml'} | {'ml': {kk: vv for kk, vv in v['ml'].items() if kk != 'sister_ids'}}) for k, v in out.items()}, indent=1, default=str))


if __name__ == '__main__':
    main()
