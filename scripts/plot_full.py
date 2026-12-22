#!/usr/bin/env python
"""Full-run figure (static PNG).

A: how sure Evo 2 is of the native base at each Irga6 key position, across IRG genera
   (certainty percentile within gene; one dot per genus = genus median).
B: mean missense cost (19 amino-acid changes) at the same positions, one dot per genus.
C: residue 106, IRGs vs same-genus controls (genus means of the certainty percentile).
"""
import argparse, csv, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from build_panel import irg_keys  # noqa: E402

BLUE, ORANGE = '#257de0', '#f47230'
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
ORDER = [('Ploop_G1', 'G76'), ('Ploop_G4', 'G79'), ('Ploop_G6', 'G81'), ('Ploop_K', 'K82'), ('Ploop_S', 'S83'),
         ('switchI_T', 'T102'), ('res106', '106'), ('G3_D', 'D126'), ('G3_G', 'G129'), ('res159', '159'),
         ('random', 'random\ncodons')]


def style(ax):
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)


def strip(ax, groups, color, rng):
    for x, vals in enumerate(groups):
        if not len(vals):
            continue
        jit = rng.uniform(-0.22, 0.22, len(vals))
        ax.scatter(x + jit, vals, s=9, color=color, alpha=0.45, lw=0)
        ax.plot([x - 0.32, x + 0.32], [np.median(vals)] * 2, color=INK, lw=2, solid_capstyle='round')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--windows', required=True); ap.add_argument('--panel', required=True)
    ap.add_argument('--res', required=True); ap.add_argument('--aln-irg', required=True)
    ap.add_argument('--aln-all', required=True); ap.add_argument('--ctrl-ids', required=True)
    ap.add_argument('--out', default='full_figure.png')
    a = ap.parse_args(); R = Path(a.res); rng = np.random.default_rng(0)
    genes = {g['name']: g for g in csv.DictReader(open(Path(a.windows) / 'genes.tsv'), delimiter='\t')}
    c = np.load(R / 'certainty.npz')
    ki, ka = irg_keys(a.aln_irg), irg_keys(a.aln_all)
    keep = {l.strip() for l in open(a.ctrl_ids)}

    # A: certainty percentile per key label, genus medians
    pa = defaultdict(lambda: defaultdict(list))
    for n, g in genes.items():
        if g['role'] != 'IRG':
            continue
        for i, (lab, _) in ki.get(g['protein_id'], {}).items():
            pa[lab][g['genus']].append(c[f'pct::{n}'][i])
    rnd_idx = defaultdict(set)
    for r in csv.DictReader(open(Path(a.panel) / 'panel_codons.tsv'), delimiter='\t'):
        if r['role'] == 'IRG' and r['label'] == 'random':
            rnd_idx[r['name']].add(int(r['res_idx']))
    for n, idx in rnd_idx.items():
        pa['random'][genes[n]['genus']].append(float(np.median([c[f'pct::{n}'][i] for i in idx])))

    # B: mean missense cost per labelled codon, genus medians
    mm = defaultdict(lambda: defaultdict(list))
    for v in csv.DictReader(open(R / 'variant_scores.tsv'), delimiter='\t'):
        if genes[v['name']]['role'] == 'IRG' and v['cls'] == 'missense':
            mm[(v['name'], v['label'])][v['res_idx']].append(float(v['delta']))
    pb = defaultdict(lambda: defaultdict(list))
    for (n, lab), d in mm.items():
        per_codon = [np.mean(x) for x in d.values()]
        pb[lab][genes[n]['genus']].append(float(np.median(per_codon)))

    # C: residue 106, IRG vs controls (genus means)
    gi, gc = defaultdict(list), defaultdict(list)
    for n, g in genes.items():
        src = ki if g['role'] == 'IRG' else ka if (g['role'] == 'CTRL' and g['protein_id'] in keep) else None
        if src is None:
            continue
        k = [i for i, (lab, _) in src.get(g['protein_id'], {}).items() if lab == 'res106']
        if k:
            (gi if g['role'] == 'IRG' else gc)[g['genus']].append(c[f'pct::{n}'][k[0]])

    fig = plt.figure(figsize=(11, 7.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[4.2, 1], hspace=0.45, wspace=0.25)
    axA, axB, axC = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])
    labs = [l for l, _ in ORDER]; ticks = [t for _, t in ORDER]
    strip(axA, [[np.median(v) for v in pa[l].values()] for l in labs], BLUE, rng)
    axA.axhline(90, color=INK2, lw=0.8, ls='--'); axA.text(len(labs) - 0.5, 91, '90th', color=INK2, fontsize=7, ha='right', va='bottom')
    axA.set_ylim(0, 102); axA.set_ylabel('certainty percentile\nwithin gene', color=INK2, fontsize=9)
    axA.set_title('A  How sure Evo 2 is of the native codon (IRGs; one dot per genus; shaded = P-loop)', loc='left', fontsize=10, color=INK)
    strip(axB, [[np.median(v) for v in pb[l].values()] for l in labs], BLUE, rng)
    axB.axhline(0, color=AXIS, lw=0.8)
    axB.set_ylabel('mean missense score\n(more negative = costlier)', color=INK2, fontsize=9)
    axB.set_title('B  How much Evo 2 penalises amino-acid changes there', loc='left', fontsize=10, color=INK)
    for ax in (axA, axB):
        ax.set_xticks(range(len(labs))); ax.set_xticklabels(ticks); ax.set_xlim(-0.6, len(labs) - 0.4)
        ax.axvspan(-0.5, 4.5, color='#f9f9f9', zorder=0); style(ax)
    xi, xc = [np.mean(v) for v in gi.values()], [np.mean(v) for v in gc.values()]
    strip(axC, [xi, xc], BLUE, rng); axC.collections[-1].set_color(ORANGE)
    axC.set_xticks([0, 1]); axC.set_xticklabels([f'IRG\n{len(xi)} genera', f'control\n{len(xc)} genera'])
    axC.set_xlim(-0.6, 1.6); axC.set_ylim(0, 102); style(axC)
    axC.set_title('C  Residue 106', loc='left', fontsize=10, color=INK)
    axC.set_ylabel('certainty percentile (genus mean)', color=INK2, fontsize=9)
    fig.text(0.01, 0.005, 'Black bar = median over genera. Evo 2 7B, 8,192-nt windows, both strands.',
             color=INK2, fontsize=7)
    fig.savefig(R / a.out, dpi=170, bbox_inches='tight', facecolor='white')
    print('wrote', R / a.out)


if __name__ == '__main__':
    main()
