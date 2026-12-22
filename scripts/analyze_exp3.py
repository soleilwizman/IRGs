#!/usr/bin/env python
"""Experiment 3 readout (docs/predictions_2026-12-22_exp3.md, amendment A8).

Written and committed before any Experiment 3 sequence was scored.
Inputs: results dir with exp3_scores.tsv; windows_full/genes.tsv (genus, new_vs_r220).
"""
import argparse, csv, json
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import wilcoxon, mannwhitneyu


def holm(ps):
    order = sorted(range(len(ps)), key=lambda i: ps[i]); adj = [0.0] * len(ps); run = 0.0
    for r, i in enumerate(order):
        run = max(run, min(1.0, (len(ps) - r) * ps[i])); adj[i] = run
    return adj


def gmed(per_gene, genus):
    g = defaultdict(list)
    for n, x in per_gene.items():
        if np.isfinite(x): g[genus[n]].append(x)
    return {k: float(np.median(v)) for k, v in g.items()}


def verdict(med, p_adj, low, high, lab_low, lab_high):
    if med <= low and p_adj < 0.01: return lab_low
    if med > high: return lab_high
    return 'in between'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--res', required=True); ap.add_argument('--windows', required=True)
    ap.add_argument('--keep-names', default=''); ap.add_argument('--tag', default='exp3')
    a = ap.parse_args(); R = Path(a.res)
    genes = {g['name']: g for g in csv.DictReader(open(Path(a.windows) / 'genes.tsv'), delimiter='\t')}
    genus = {n: g['genus'] for n, g in genes.items()}
    rows = list(csv.DictReader(open(R / 'exp3_scores.tsv'), delimiter='\t'))
    D = defaultdict(lambda: defaultdict(dict))   # name -> site -> kind -> delta_total
    kn = {l.strip() for l in open(a.keep_names) if l.strip()} if a.keep_names else None
    for r in rows:
        if kn is not None and not r['name'].startswith('animal|') and r['name'] not in kn:
            continue
        D[r['name']][r['site']][r['kind']] = float(r['delta_total'])
    out = {}

    def z_table(name):
        s = D[name]['s91']; rnd = np.array([v for k, v in s.items() if k.startswith('random')])
        mu, sd = rnd.mean(), rnd.std(ddof=1)
        return {k: (v - mu) / sd for k, v in s.items() if not k.startswith('random')}, mu, sd

    irg = [n for n in D if not n.startswith('animal|') and genes[n]['role'] == 'IRG']
    ctrl = [n for n in D if not n.startswith('animal|') and genes[n]['role'] == 'CTRL']
    A, cons_irg, nonan, B, cons_loop_gap = {}, {}, {}, {}, {}
    per_insertion = defaultdict(dict)
    for n in irg:
        z, mu, sd = z_table(n)
        an = [v for k, v in z.items() if k.startswith('animal:')]
        A[n] = float(np.median(an)); cons_irg[n] = z['consensus:LKDED']
        nonan[n] = float(np.median([v for k, v in z.items() if k.startswith('nonanimal:')]))
        for k, v in z.items(): per_insertion[k][n] = v
        loops = [s for s in D[n] if s.startswith('L')]
        lr = np.array([v for s in loops for k, v in D[n][s].items() if k.startswith('random')])
        if len(lr) >= 10:
            B[n] = (mu - lr.mean()) / lr.std(ddof=1)
            cons_loop_gap[n] = D[n]['s91']['consensus:LKDED'] - np.median([D[n][s]['consensus:LKDED'] for s in loops])
    gA, gB = gmed(A, genus), gmed(B, genus)
    pA = float(wilcoxon(list(gA.values()), alternative='less').pvalue)
    pB = float(wilcoxon(list(gB.values()), alternative='less').pvalue)
    adjA, adjB = holm([pA, pB])
    mA, mB = float(np.median(list(gA.values()))), float(np.median(list(gB.values())))
    out['E3a'] = dict(n_genes=len(A), n_genera=len(gA), median_over_genera=mA, frac_genera_below_minus2=float(np.mean([x <= -2 for x in gA.values()])),
                      wilcoxon_p=pA, holm_p=adjA, verdict=verdict(mA, adjA, -2, -1, 'disfavored', 'tolerated'))
    out['E3b'] = dict(n_genes=len(B), n_genera=len(gB), median_over_genera=mB, wilcoxon_p=pB, holm_p=adjB,
                      verdict=verdict(mB, adjB, -2, -1, 'site tightly constrained', 'site as tolerant as other loops'))
    # exploratory
    gC_irg = gmed(cons_irg, genus)
    cons_ctrl = {n: z_table(n)[0]['consensus:LKDED'] for n in ctrl}
    gC_ctrl = gmed(cons_ctrl, genus)
    out['E3c_family'] = dict(irg_genera=len(gC_irg), ctrl_genera=len(gC_ctrl),
                             irg_median=float(np.median(list(gC_irg.values()))), ctrl_median=float(np.median(list(gC_ctrl.values()))),
                             mannwhitney_two_sided_p=float(mannwhitneyu(list(gC_irg.values()), list(gC_ctrl.values())).pvalue))
    out['exploratory'] = dict(
        consensus_z_irg_median_over_genera=float(np.median(list(gC_irg.values()))),
        nonanimal_z_irg_median_over_genera=float(np.median(list(gmed(nonan, genus).values()))),
        consensus_s91_minus_median_loops_total_ll=float(np.median(list(gmed(cons_loop_gap, genus).values()))),
        per_insertion_median_over_genera={k: float(np.median(list(gmed(v, genus).values()))) for k, v in sorted(per_insertion.items())})
    new = {n: v for n, v in A.items() if genes[n]['new_vs_r220'] == 'True'}
    gN = gmed(new, genus)
    out['E3a_heldout_new_genomes'] = dict(n_genes=len(new), n_genera=len(gN), median_over_genera=float(np.median(list(gN.values()))) if gN else None)
    # E3d animal deletions
    dd = {}
    for n in [n for n in D if n.startswith('animal|')]:
        s91 = D[n]['s91']['deletion']; loops = {s: D[n][s]['deletion'] for s in D[n] if s.startswith('L')}
        dd[n.split('|')[1]] = dict(s91=s91, loops=loops, s91_below_all=bool(loops) and all(s91 < v for v in loops.values()),
                                   s91_minus_median_loops=s91 - float(np.median(list(loops.values()))) if loops else None)
    k = sum(x['s91_below_all'] for x in dd.values())
    out['E3d'] = dict(n_genes=len(dd), n_s91_below_all=k,
                      verdict='depend on the insertion' if k >= 7 else 'do not depend' if k <= 3 else 'in between', genes=dd)
    # reference: same E3a on the per-base-mean score (not planned)
    json.dump(out, open(R / f'readout_{a.tag}.json', 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ('exploratory',)}, indent=1, default=float)[:3000])


if __name__ == '__main__':
    main()
