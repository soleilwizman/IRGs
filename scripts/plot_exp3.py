#!/usr/bin/env python
"""Experiment 3 figure (static PNG).

A: each named insertion at the site, in standard deviations from random insertions there
   (one dot per IRG genus; black bar = median over genera).
B: is the site stricter than other loops? per genus, B statistic (A8 E3b).
C: animal consensus at the site, IRGs vs controls (genus medians of z).
D: animal IRGs: cost of deleting the 5 residues at the site vs at other loops.
"""
import argparse, csv
from collections import defaultdict
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SHORT = {'Mm_Irga6': 'Irga6', 'Mm_Irgb6': 'Irgb6', 'Mm_Irgm1': 'Irgm1', 'Hs_IRGC': 'IRGC', 'Xt_IRG': 'frog',
         'Dr_IRG1': 'fish 1', 'Dr_IRG2': 'fish 2', 'Pb_IRG': 'python', 'Bb_IRG': 'lancelet', 'Ma_IRG': 'clam',
         'Ac_IRG': 'coral', 'Rf_IRG': 'rhizarian', 'Sm_IRG': 'dinofl. 1', 'Pc_IRG': 'dinofl. 2', 'Cp_IRG': 'moss'}
BLUE, ORANGE, GREY = '#257de0', '#f47230', '#9c9c9c'
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'


def style(ax):
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'): ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=8); ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)


def strip(ax, groups, colors, rng, s=9):
    for x, (vals, col) in enumerate(zip(groups, colors)):
        if not len(vals): continue
        ax.scatter(x + rng.uniform(-0.22, 0.22, len(vals)), vals, s=s, color=col, alpha=0.45, lw=0)
        ax.plot([x - 0.32, x + 0.32], [np.median(vals)] * 2, color=INK, lw=2, solid_capstyle='round')


def gmed(d, genus):
    g = defaultdict(list)
    for n, x in d.items(): g[genus[n]].append(x)
    return [float(np.median(v)) for v in g.values()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--res', required=True); ap.add_argument('--windows', required=True)
    ap.add_argument('--insertions', required=True); ap.add_argument('--out', default='exp3_figure.png')
    a = ap.parse_args(); R = Path(a.res); rng = np.random.default_rng(0)
    genes = {g['name']: g for g in csv.DictReader(open(Path(a.windows) / 'genes.tsv'), delimiter='\t')}
    genus = {n: g['genus'] for n, g in genes.items()}
    named = [l.rstrip('\n').split('\t') for l in open(a.insertions) if l.strip() and not l.startswith('#')]
    D = defaultdict(lambda: defaultdict(dict))
    for r in csv.DictReader(open(R / 'exp3_scores.tsv'), delimiter='\t'):
        D[r['name']][r['site']][r['kind']] = float(r['delta_total'])
    z = defaultdict(dict); B = {}; zc_ctrl = {}
    for n, sites in D.items():
        if n.startswith('animal|'): continue
        s = sites['s91']; rnd = np.array([v for k, v in s.items() if k.startswith('random')])
        mu, sd = rnd.mean(), rnd.std(ddof=1)
        if genes[n]['role'] == 'IRG':
            for k, v in s.items():
                if not k.startswith('random'): z[k][n] = (v - mu) / sd
            lr = np.array([v for st in sites if st.startswith('L') for k, v in sites[st].items() if k.startswith('random')])
            if len(lr) >= 10: B[n] = (mu - lr.mean()) / lr.std(ddof=1)
        else:
            zc_ctrl[n] = (s['consensus:LKDED'] - mu) / sd

    fig = plt.figure(figsize=(13.5, 7.8))
    gs = fig.add_gridspec(2, 3, width_ratios=[3.2, 0.9, 1.6], hspace=0.55, wspace=0.35)
    axA = fig.add_subplot(gs[0, :]); axB = fig.add_subplot(gs[1, 0]); axC = fig.add_subplot(gs[1, 1]); axD = fig.add_subplot(gs[1, 2])
    kinds = [(f'{g}:{l}', l, g, aa) for l, g, aa, *_ in named]
    groups = [gmed(z[k], genus) for k, *_ in kinds]
    cols = [INK if g == 'consensus' else BLUE if g == 'animal' else ORANGE for _, _, g, _ in kinds]
    strip(axA, groups, cols, rng)
    for y, ls in ((-1, ':'), (-2, '--')): axA.axhline(y, color=INK2, lw=0.8, ls=ls)
    axA.axhline(0, color=AXIS, lw=0.8)
    axA.set_xticks(range(len(kinds)))
    axA.set_xticklabels([f'{aa}\n{"consensus" if g == "consensus" else SHORT.get(l, l)}' for _, l, g, aa in kinds], fontsize=7)
    axA.set_ylabel('z vs 20 random\ninsertions at the site', color=INK2, fontsize=9)
    axA.set_title('A  Animal (blue) and non-animal (orange) insertions placed in bacterial IRGs, one dot per genus',
                  loc='left', fontsize=10, color=INK)
    axA.text(len(kinds) - 0.45, -2.08, ' −2: "disfavored" at or below', color=INK2, fontsize=7, va='top')
    axA.text(len(kinds) - 0.45, -0.92, ' −1: "tolerated" above', color=INK2, fontsize=7, va='bottom')
    axA.set_xlim(-0.6, len(kinds) + 1.8); style(axA)
    bg = gmed(B, genus)
    strip(axB, [bg], [BLUE], rng)
    for y, ls in ((-1, ':'), (-2, '--')): axB.axhline(y, color=INK2, lw=0.8, ls=ls)
    axB.axhline(0, color=AXIS, lw=0.8)
    axB.set_xticks([0]); axB.set_xticklabels([f'random insertions:\nsite vs 5 other loops\n{len(bg)} genera'], fontsize=8)
    axB.set_ylabel('z (site − other loops)', color=INK2, fontsize=9)
    axB.set_title('B  Is the site stricter than other loops?', loc='left', fontsize=10, color=INK); axB.set_xlim(-1, 1); style(axB)
    gi, gc = gmed(z['consensus:LKDED'], genus), gmed(zc_ctrl, genus)
    strip(axC, [gi, gc], [BLUE, ORANGE], rng)
    axC.axhline(0, color=AXIS, lw=0.8)
    axC.set_xticks([0, 1]); axC.set_xticklabels([f'IRG\n{len(gi)}', f'control\n{len(gc)}'], fontsize=8)
    axC.set_ylabel('consensus z (genus median)', color=INK2, fontsize=9)
    axC.set_title('C  Family', loc='left', fontsize=10, color=INK); axC.set_xlim(-0.6, 1.6); style(axC)
    an = sorted(n for n in D if n.startswith('animal|'))
    for y, n in enumerate(an):
        loops = [v for st, d in D[n].items() if st.startswith('L') for v in d.values()]
        axD.scatter(loops, [y] * len(loops), s=14, color=GREY, lw=0, zorder=2)
        axD.scatter([D[n]['s91']['deletion']], [y], s=26, color=BLUE, lw=0, zorder=3)
    axD.set_yticks(range(len(an))); axD.set_yticklabels([n.split('|')[1].replace('_', ' ') for n in an], fontsize=7)
    axD.set_xlabel('change in total log-likelihood (lower = costlier)', color=INK2, fontsize=8)
    axD.set_title('D  Deleting 5 residues in animal IRGs:\n    at the site (blue) vs other loops (grey)', loc='left', fontsize=10, color=INK)
    style(axD); axD.xaxis.grid(True, color=GRID, lw=0.6); axD.yaxis.grid(False)
    fig.text(0.01, 0.005, 'Evo 2 7B, 8,192-nt windows, both strands; score = change in total log-likelihood. Dotted −1 and dashed −2: '
             'pre-registered thresholds (A8).', color=INK2, fontsize=7)
    fig.savefig(R / a.out, dpi=170, bbox_inches='tight', facecolor='white')
    print('wrote', R / a.out)


if __name__ == '__main__':
    main()
