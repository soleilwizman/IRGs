#!/usr/bin/env python
"""Experiment 2a figure (static PNG). Share of loci with at least one defense / mobile-marked gene
among the 10 genes on each side, by kind of locus; point = share of loci, whisker = 95% interval from
resampling genera. Panel C: per genus, IRG vs random defense fraction (the plan's paired view)."""
import csv, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BLUE, GREY = '#257de0', '#9c9c9c'
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
KINDS = [('IRG', 'bacterial IRG'), ('CTRL', 'related GTPase'), ('RANDOM', 'random gene'), ('HK', 'housekeeping GTPase')]


def style(ax):
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'): ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=8); ax.set_axisbelow(True)


def boot(rows, key, rng, n=2000):
    by = defaultdict(list)
    for r in rows: by[r['genus']].append(r[key])
    gs = list(by); est = np.mean([x for g in gs for x in by[g]])
    bs = []
    for _ in range(n):
        pick = rng.choice(len(gs), len(gs))
        bs.append(np.mean([x for i in pick for x in by[gs[i]]]))
    return est, np.percentile(bs, 2.5), np.percentile(bs, 97.5)


def main():
    R = Path(sys.argv[1]); rng = np.random.default_rng(0)
    rows = list(csv.DictReader(open(R / 'exp2a_loci_scores.tsv'), delimiter='\t'))
    for r in rows:
        r['anyd'] = float(r['any_defense'] == 'True'); r['anym'] = float(float(r['mobile']) > 0); r['d'] = float(r['defense'])
    fig = plt.figure(figsize=(12, 4.2))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.25, 1], wspace=0.95)
    for j, (key, title) in enumerate((('anyd', 'A  Loci with a defense gene\n    among their 20 neighbours'),
                                       ('anym', 'B  Loci with a prophage or plasmid\n    mark among their 20 neighbours'))):
        ax = fig.add_subplot(gs[0, j])
        for y, (k, lab) in enumerate(KINDS):
            rs = [r for r in rows if r['kind'] == k]
            e, lo, hi = boot(rs, key, rng)
            col = BLUE if k == 'IRG' else GREY
            ax.plot([100 * lo, 100 * hi], [y, y], color=col, lw=2, solid_capstyle='round')
            ax.scatter([100 * e], [y], s=60, color=col, zorder=3, edgecolor='white', lw=1.5)
            ax.text(100 * hi + 0.6, y, f'{100 * e:.0f}%  (n={len(rs)})', va='center', fontsize=8, color=INK2)
        ax.set_yticks(range(len(KINDS))); ax.set_yticklabels([lab for _, lab in KINDS], fontsize=8.5)
        ax.invert_yaxis(); ax.set_xlim(0, 32 if key == 'anyd' else 16); ax.xaxis.grid(True, color=GRID, lw=0.6)
        ax.set_xlabel('% of loci', color=INK2, fontsize=8); ax.set_title(title, loc='left', fontsize=10, color=INK); style(ax)
    ax = fig.add_subplot(gs[0, 2])
    g = defaultdict(lambda: defaultdict(list))
    for r in rows: g[r['genus']][r['kind']].append(r['d'])
    xs, ys = [], []
    for k, v in g.items():
        if v['IRG'] and v['RANDOM']:
            xs.append(100 * np.mean(v['RANDOM'])); ys.append(100 * np.mean(v['IRG']))
    xs, ys = np.array(xs), np.array(ys)
    jit = lambda a: a + rng.uniform(-0.35, 0.35, len(a)) * (a == 0)
    ax.scatter(jit(xs), jit(ys), s=14, color=BLUE, alpha=0.55, lw=0)
    m = 35
    out_ = ys > m
    ys_c = np.where(out_, m - 0.5, ys)
    ax.collections[-1].remove()
    ax.scatter(jit(xs), jit(ys_c), s=14, color=BLUE, alpha=0.55, lw=0)
    for x0, y0 in zip(xs[out_], ys[out_]):
        ax.annotate(f'{y0:.0f}% (off scale)', (x0, m - 0.5), xytext=(x0 + 4, m - 3), fontsize=7, color=INK2,
                    arrowprops=dict(arrowstyle='-', color=AXIS, lw=0.8))
    ax.plot([0, m], [0, m], color=AXIS, lw=1, ls='--'); ax.set_xlim(-1, m); ax.set_ylim(-1, m)
    above, below = int((ys > xs).sum()), int((ys < xs).sum())
    ax.text(0.30, 0.20, f'{above} genera above the line\n{below} below, {len(xs) - above - below} at zero for both',
            transform=ax.transAxes, va='top', fontsize=8, color=INK2)
    ax.set_xlabel('random loci: % of neighbours in a defense system', color=INK2, fontsize=8)
    ax.set_ylabel('IRG loci: % of neighbours', color=INK2, fontsize=8)
    ax.set_title('C  Per genus, IRG vs random loci', loc='left', fontsize=10, color=INK); style(ax)
    ax.grid(True, color=GRID, lw=0.6)
    fig.text(0.01, -0.06, 'Defense = gene in a DefenseFinder 3.0 or PADLOC 2.0 system (PADLOC DMS_other excluded); mobile = inside a geNomad '
             'provirus or on a window geNomad calls plasmid/virus. Whiskers: 95% intervals from resampling genera. 105 genera, 217 genomes.',
             color=INK2, fontsize=7)
    fig.savefig(R / 'exp2a_figure.png', dpi=170, bbox_inches='tight', facecolor='white')
    print('wrote', R / 'exp2a_figure.png')


if __name__ == '__main__':
    main()
