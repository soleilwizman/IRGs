#!/usr/bin/env python
"""Merge pilot parts (windows, panel, results) into one set for analyze_pilot.py / plot_pilot.py."""
import argparse, shutil
from pathlib import Path
import numpy as np


def cat_tsv(paths, out):
    with open(out, 'w') as fh:
        for i, p in enumerate(paths):
            lines = open(p).read().splitlines(True)
            fh.writelines(lines if i == 0 else lines[1:])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--parts', required=True, help='windows_dir:panel_dir:res_dir,...')
    ap.add_argument('--out-windows', required=True); ap.add_argument('--out-panel', required=True)
    ap.add_argument('--out-res', required=True)
    a = ap.parse_args()
    parts = [p.split(':') for p in a.parts.split(',')]
    for d in (a.out_windows, a.out_panel, a.out_res):
        Path(d).mkdir(parents=True, exist_ok=True)
    cat_tsv([Path(w) / 'genes.tsv' for w, _, _ in parts], Path(a.out_windows) / 'genes.tsv')
    for fa in ('short_8192.fa', 'long_pm20k.fa', 'cds.fa', 'prot.fa'):
        with open(Path(a.out_windows) / fa, 'w') as fh:
            for w, _, _ in parts:
                fh.write(open(Path(w) / fa).read())
    cat_tsv([Path(p) / 'panel_codons.tsv' for _, p, _ in parts], Path(a.out_panel) / 'panel_codons.tsv')
    cat_tsv([Path(r) / 'variant_scores.tsv' for _, _, r in parts], Path(a.out_res) / 'variant_scores.tsv')
    merged = {}
    for _, _, r in parts:
        z = np.load(Path(r) / 'fastpass.npz')
        for k in z.files:
            assert k not in merged, k
            merged[k] = z[k]
    np.savez_compressed(Path(a.out_res) / 'fastpass.npz', **merged)
    print('merged', len(parts), 'parts;', len(merged) // 4, 'genes')


if __name__ == '__main__':
    main()
