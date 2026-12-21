#!/usr/bin/env python
"""Read the pilot against the predictions file (docs/predictions_2026-12-21.md).

Gates P1, P2 get pass/fail. P3, P5, P6 are descriptive in the pilot (4-5 genera).
"""
import argparse, csv, json
from collections import defaultdict
from pathlib import Path
import numpy as np


def spearman(x, y):
    rx = np.argsort(np.argsort(x)); ry = np.argsort(np.argsort(y))
    return float(np.corrcoef(rx, ry)[0, 1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--windows', required=True)
    ap.add_argument('--panel', required=True)
    ap.add_argument('--res', required=True)
    a = ap.parse_args()
    R = Path(a.res)
    genes = {g['name']: g for g in csv.DictReader(open(Path(a.windows) / 'genes.tsv'), delimiter='\t')}
    fp = np.load(R / 'fastpass.npz')
    panel = list(csv.DictReader(open(Path(a.panel) / 'panel_codons.tsv'), delimiter='\t'))
    var = list(csv.DictReader(open(R / 'variant_scores.tsv'), delimiter='\t'))

    # certainty per codon, both strands
    cert, pct, rows = {}, {}, []
    for n, g in genes.items():
        f, r = fp[f'fwd::{n}'], fp[f'rc::{n}']
        L = len(f) + 1; off = int(g['short_cds_off']); nres = int(g['prot_len'])
        pf = np.exp(f); pr = np.exp(r)
        def p_fwd(t): return pf[t - 1]
        def p_rc(t): return pr[(L - 1 - t) - 1]
        c = np.array([np.mean([p_fwd(off + 3 * i), p_fwd(off + 3 * i + 1)]) * 0.5 +
                      np.mean([p_rc(off + 3 * i), p_rc(off + 3 * i + 1)]) * 0.5 for i in range(nres)])
        cf = np.array([np.mean([p_fwd(off + 3 * i), p_fwd(off + 3 * i + 1)]) for i in range(nres)])
        idx = np.arange(1, nres)  # exclude start codon; stop codon is outside prot_len
        vals = c[idx]
        p = np.full(nres, np.nan)
        for i in idx:
            lower = (vals < c[i]).sum(); ties = (vals == c[i]).sum() - 1
            p[i] = 100 * (lower + 0.5 * ties) / (len(vals) - 1)
        cert[n], pct[n] = c, p
        cert[n + '::fwd'] = cf
    out = {}

    # P1 per gene
    by = defaultdict(lambda: defaultdict(list))
    for v in var:
        by[v['name']][v['cls']].append(float(v['delta']))
    p1 = {}
    for n in genes:
        m = {k: float(np.mean(x)) for k, x in by[n].items()}
        p1[n] = dict(m, ok=m['stop'] < m['missense'] < m['silent'])
    frac1 = np.mean([d['ok'] for d in p1.values()])
    out['P1'] = dict(per_gene=p1, frac=float(frac1), rule='>= 0.90', pass_=bool(frac1 >= 0.9))

    # P2: housekeeping GD1 P-loop K percentile, genus median >= 90 in >= 80% of genera
    hk = defaultdict(list); hk_all = []
    for r in panel:
        if r['role'] in ('Era', 'Der', 'EngB') and r['label'] == 'GD1_Ploop_K':
            v = pct[r['name']][int(r['res_idx'])]
            hk[genes[r['name']]['genus']].append(v); hk_all.append((r['name'], v))
    gmed2 = {k: float(np.median(v)) for k, v in hk.items()}
    frac2 = np.mean([v >= 90 for v in gmed2.values()])
    out['P2'] = dict(per_gene=hk_all, genus_median=gmed2, frac=float(frac2), rule='>= 0.80',
                     pass_=bool(frac2 >= 0.8))
    gd2 = [(r['name'], pct[r['name']][int(r['res_idx'])]) for r in panel if r['label'] == 'GD2_Ploop_K']
    out['P2_GD2_descriptive'] = gd2

    # IRG key residues
    irg_rows = [r for r in panel if r['role'] == 'IRG' and r['label'] != 'random']
    key = defaultdict(dict)
    for r in irg_rows:
        key[r['name']][r['label']] = (r['res_aa'] + str(int(r['res_idx']) + 1), round(float(pct[r['name']][int(r['res_idx'])]), 1))
    out['IRG_key_percentiles'] = key
    # P3 descriptive
    p3 = defaultdict(list)
    for n, d in key.items():
        p3[genes[n]['genus']].append(np.median([d[k][1] for k in ('Ploop_K', 'G3_D', 'G3_G') if k in d]))
    out['P3_descriptive'] = {k: float(np.median(v)) for k, v in p3.items()}
    # P6 descriptive
    out['P6_descriptive'] = {n: key[n].get('res159') for n in key}
    # P5 descriptive: at res106
    p5 = {}
    for n in key:
        vv = [v for v in var if v['name'] == n and v['label'] == 'res106']
        ref = vv[0]['ref_aa']; swap = 'D' if ref == 'E' else 'E'
        d = {v['alt_aa']: float(v['delta']) for v in vv}
        p5[n] = dict(ref=ref, swap=d[swap], to_A=d['A'], to_Q=d['Q'],
                     swap_cheaper=d[swap] > np.mean([d['A'], d['Q']]),
                     rank_of_swap_among_19=int(sorted(d.values(), reverse=True).index(d[swap]) + 1))
    out['P5_descriptive'] = p5

    # sanity: strand averaging (forward-only vs averaged variant deltas)
    fd = np.array([float(v['fwd_delta']) for v in var]); dd = np.array([float(v['delta']) for v in var])
    out['check_strand_rank_corr'] = dict(spearman=spearman(fd, dd), rule='>= 0.8')
    # certainty forward-only vs averaged
    out['check_certainty_fwd_vs_avg'] = {n: spearman(cert[n + '::fwd'][1:], cert[n][1:]) for n in genes}
    # missense delta per codon vs certainty (does the fast pass agree with the full pass?)
    md = defaultdict(list)
    for v in var:
        if v['cls'] == 'missense':
            md[(v['name'], int(v['res_idx']))].append(float(v['delta']))
    xs = [cert[n][i] for (n, i) in md]; ys = [np.mean(x) for x in md.values()]
    out['fast_vs_full_spearman'] = spearman(np.array(xs), -np.array(ys))
    json.dump(out, open(R / 'pilot_readout.json', 'w'), indent=1, default=float)
    np.savez(R / 'certainty.npz', **{k: v for k, v in cert.items()}, **{f'pct::{k}': v for k, v in pct.items()})
    print(json.dumps({k: out[k] for k in ('P1', 'P2')}, indent=1, default=float)[:3000])
    for k in ('IRG_key_percentiles', 'P3_descriptive', 'P5_descriptive', 'P6_descriptive', 'P2_GD2_descriptive',
              'check_strand_rank_corr', 'fast_vs_full_spearman'):
        print(k, json.dumps(out[k], default=float, indent=0))


if __name__ == '__main__':
    main()
