#!/usr/bin/env python
"""Pilot figure: per-codon certainty percentile along each IRG (Irga6 numbering), key residues marked,
plus the housekeeping GTPase P-loop lysine percentiles."""
import argparse, csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from Bio import AlignIO


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--windows', required=True); ap.add_argument('--panel', required=True)
    ap.add_argument('--aln', required=True); ap.add_argument('--res', required=True)
    a = ap.parse_args(); R = Path(a.res)
    genes = {g['name']: g for g in csv.DictReader(open(Path(a.windows) / 'genes.tsv'), delimiter='\t')}
    c = np.load(R / 'certainty.npz')
    aln = AlignIO.read(a.aln, 'fasta')
    ref = next(r for r in aln if r.id.startswith('Irga6'))
    colpos, n = {}, 0
    for i, ch in enumerate(str(ref.seq)):
        if ch != '-':
            n += 1
        colpos[i] = n if ch != '-' else n + 0.5
    irgs = [k for k, g in genes.items() if g['role'] == 'IRG']
    fig, axes = plt.subplots(len(irgs), 1, figsize=(10, 1.5 * len(irgs) + 0.6), sharex=True)
    keys = {82: 'K82', 106: '106', 129: 'G129', 159: '159'}
    for ax, name in zip(axes, irgs):
        pid = genes[name]['protein_id']
        row = next(r for r in aln if r.id == pid); s = str(row.seq)
        pct = c[f'pct::{name}']; xs, ys = [], []; k = -1
        for i, ch in enumerate(s):
            if ch != '-':
                k += 1
                if k > 0:
                    xs.append(colpos[i]); ys.append(pct[k])
        xs_a, ys_a = np.array(xs, float), np.array(ys, float)
        sm = np.array([np.median(ys_a[max(0, j - 4):j + 5]) for j in range(len(ys_a))])
        # break lines across alignment gaps longer than 5 Irga6 residues
        brk = np.where(np.diff(xs_a) > 5)[0] + 1
        for seg_x, seg_y, seg_s in zip(np.split(xs_a, brk), np.split(ys_a, brk), np.split(sm, brk)):
            ax.plot(seg_x, seg_y, lw=0.6, color='#555555')
            ax.plot(seg_x, seg_s, lw=1.4, color='#1f5fa8')
        for p, lab in keys.items():
            ax.axvline(p, color='#c0392b', lw=0.6, ls=':')
        ax.axhline(90, color='#999999', lw=0.5, ls='--')
        ax.set_ylim(0, 102); ax.set_yticks([0, 50, 90])
        ax.text(0.005, 0.92, f"{genes[name]['genus']} {pid}", transform=ax.transAxes, fontsize=8, va='top')
    for p, lab in keys.items():
        axes[0].text(p, 104, lab, color='#c0392b', fontsize=7, ha='center')
    axes[-1].set_xlabel('Irga6 residue (aligned)')
    fig.text(0.01, 0.5, 'certainty percentile within gene', rotation=90, va='center', fontsize=9)
    fig.tight_layout(rect=(0.03, 0, 1, 1))
    fig.savefig(R / 'irg_certainty_along_protein.png', dpi=160)
    print('wrote', R / 'irg_certainty_along_protein.png')


if __name__ == '__main__':
    main()
