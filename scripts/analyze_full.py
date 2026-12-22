#!/usr/bin/env python
"""Full-run readout against the predictions file (P1-P6 as amended by A1-A6, plus the held-out check).

Written and committed before any full-run gene was scored.
Inputs: windows dir (genes.tsv), panel dir (panel_codons.tsv), results dir (fastpass.npz,
variant_scores.tsv), the two alignments (IRG L-INS-i; IRG+CTRL --auto) with protein_id ids.
"""
import argparse, csv, json, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import mannwhitneyu, wilcoxon, spearmanr

sys.path.insert(0, str(Path(__file__).parent))
from build_panel import irg_keys, motif_keys  # noqa: E402


def certainty(fp, g):
    n = g['name']; f, r = np.exp(fp[f'fwd::{n}']), np.exp(fp[f'rc::{n}'])
    L = len(f) + 1; off = int(g['short_cds_off']); nres = int(g['prot_len'])
    pf = lambda t: f[t - 1]; pr = lambda t: r[(L - 1 - t) - 1]
    c = np.array([0.5 * np.mean([pf(off + 3 * i), pf(off + 3 * i + 1)]) +
                  0.5 * np.mean([pr(off + 3 * i), pr(off + 3 * i + 1)]) for i in range(nres)])
    v = c[1:]; p = np.full(nres, np.nan)
    for i in range(1, nres):
        p[i] = 100 * ((v < c[i]).sum() + 0.5 * ((v == c[i]).sum() - 1)) / (len(v) - 1)
    return c, p


def genus_median(d):
    """{genus: [values]} -> {genus: median}"""
    return {k: float(np.median(v)) for k, v in d.items() if len(v)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--windows', required=True); ap.add_argument('--panel', required=True)
    ap.add_argument('--res', required=True); ap.add_argument('--aln-irg', required=True)
    ap.add_argument('--aln-all', required=True); ap.add_argument('--prot', required=True, help='prot.fa of windows')
    ap.add_argument('--ctrl-ids', default='', help='restrict controls to these protein ids (one per line)')
    ap.add_argument('--tag', default='full', help='output name suffix')
    ap.add_argument('--keep-names', default='', help='A9b: restrict every role to these gene names (one per line)')
    a = ap.parse_args()
    R = Path(a.res)
    genes = {g['name']: g for g in csv.DictReader(open(Path(a.windows) / 'genes.tsv'), delimiter='\t')}
    if a.keep_names:
        kn = {l.strip() for l in open(a.keep_names) if l.strip()}
        genes = {n: g for n, g in genes.items() if n in kn}
    prot = {}
    name = None
    for line in open(a.prot):
        if line.startswith('>'):
            name = line[1:].strip(); prot[name] = ''
        else:
            prot[name] += line.strip()
    fp = np.load(R / 'fastpass.npz')
    var = [v for v in csv.DictReader(open(R / 'variant_scores.tsv'), delimiter='\t') if v['name'] in genes]
    ki, ka = irg_keys(a.aln_irg), irg_keys(a.aln_all)
    cert, pct = {}, {}
    for n, g in genes.items():
        cert[n], pct[n] = certainty(fp, g)
    out = {}
    role = lambda n: genes[n]['role']
    genus = lambda n: genes[n]['genus']

    # P1: genes with a panel
    by = defaultdict(lambda: defaultdict(list))
    for v in var:
        by[v['name']][v['cls']].append(float(v['delta']))
    p1 = {}
    for n, d in by.items():
        if role(n) != 'CTRL' and {'stop', 'missense', 'silent'} <= set(d):  # A3: IRGs + housekeeping sample
            m = {k: float(np.mean(x)) for k, x in d.items()}
            p1[n] = m['stop'] < m['missense'] < m['silent']
    f1 = float(np.mean(list(p1.values())))
    out['P1'] = dict(n_genes=len(p1), frac=f1, pass_=f1 >= 0.9,
                     by_role={r: float(np.mean([v for k, v in p1.items() if role(k) == r]))
                              for r in sorted({role(k) for k in p1})})

    # P2: every housekeeping gene, GD1 P-loop K (fast pass)
    p2 = defaultdict(list)
    for n in genes:
        if role(n) in ('Era', 'Der', 'EngB'):
            k = [i for i, (lab, _) in motif_keys(prot[n]).items() if lab == 'GD1_Ploop_K']
            if k:
                p2[genus(n)].append(pct[n][k[0]])
    gm2 = genus_median(p2); f2 = float(np.mean([v >= 90 for v in gm2.values()]))
    out['P2'] = dict(n_genera=len(gm2), frac=f2, pass_=f2 >= 0.8)

    # P3: IRG K82, D126, G129 (fast pass)
    p3 = defaultdict(list); irg106, irg_type = {}, {}
    for n in genes:
        if role(n) != 'IRG':
            continue
        k = ki.get(genes[n]['protein_id'], {})
        vals = [pct[n][i] for i, (lab, _) in k.items() if lab in ('Ploop_K', 'G3_D', 'G3_G')]
        if vals:
            p3[genus(n)].append(float(np.median(vals)))
        i106 = [i for i, (lab, _) in k.items() if lab == 'res106']
        if i106:
            irg106[n] = pct[n][i106[0]]; irg_type[n] = prot[n][i106[0]]
    gm3 = genus_median(p3); f3 = float(np.mean([v >= 90 for v in gm3.values()]))
    out['P3'] = dict(n_genera=len(gm3), frac=f3, pass_=f3 >= 0.8)
    out['IRG_type_counts'] = {aa: sum(1 for x in irg_type.values() if x == aa) for aa in sorted(set(irg_type.values()))}

    # P4: IRG 106 percentile vs control aligned residue, genus level, one-sided rank-sum
    ctrl106 = {}
    keep = {l.strip() for l in open(a.ctrl_ids)} if a.ctrl_ids else None
    for n in genes:
        if role(n) == 'CTRL' and (keep is None or genes[n]['protein_id'] in keep):
            k = [i for i, (lab, _) in ka.get(genes[n]['protein_id'], {}).items() if lab == 'res106']
            if k:
                ctrl106[n] = pct[n][k[0]]

    def p4(irg_names, ctrl_names):
        gi, gc = defaultdict(list), defaultdict(list)
        for n in irg_names:
            gi[genus(n)].append(irg106[n])
        for n in ctrl_names:
            gc[genus(n)].append(ctrl106[n])
        xi = {k: float(np.mean(v)) for k, v in gi.items()}; xc = {k: float(np.mean(v)) for k, v in gc.items()}
        res = dict(n_irg=len(irg_names), n_ctrl=len(ctrl_names), irg_genera=len(xi), ctrl_genera=len(xc),
                   irg_median=float(np.median(list(xi.values()))) if xi else None,
                   ctrl_median=float(np.median(list(xc.values()))) if xc else None)
        if len(xi) >= 3 and len(xc) >= 3:
            res['rank_sum_p_one_sided'] = float(mannwhitneyu(list(xi.values()), list(xc.values()), alternative='greater').pvalue)
            both = sorted(set(xi) & set(xc))
            if len(both) >= 5:
                res['exploratory_paired_wilcoxon_p'] = float(wilcoxon([xi[k] for k in both], [xc[k] for k in both],
                                                                      alternative='greater').pvalue)
                res['paired_genera'] = len(both)
        res['pass_'] = res.get('rank_sum_p_one_sided', 1) < 0.01
        return res
    out['P4'] = p4(list(irg106), list(ctrl106))
    out['control_residue_at_106'] = {aa: sum(1 for n in ctrl106 if prot[n][[i for i, (lab, _) in ka[genes[n]['protein_id']].items() if lab == 'res106'][0]] == aa)
                                     for aa in 'ACDEFGHIKLMNPQRSTVWY'}
    # A5: held-out genomes
    new_irg = [n for n in irg106 if genes[n]['new_vs_r220'] == 'True']
    new_ctrl = [n for n in ctrl106 if genes[n]['new_vs_r220'] == 'True']
    out['P4_heldout_new_genomes'] = p4(new_irg, list(ctrl106))  # new IRGs vs all controls
    out['P4_heldout_new_genomes']['note'] = 'new IRG genomes vs all controls; rule: same direction, at least half the effect'
    out['P4_heldout_new_genomes']['n_new_ctrl'] = len(new_ctrl)

    # P5: per IRG, swap vs mean(A, Q) at 106; per type: median over genera of per-genus median > 0
    d5 = defaultdict(dict)
    for v in var:
        if v['label'] == 'res106' and role(v['name']) == 'IRG' and v['cls'] == 'missense':
            d5[v['name']][v['alt_aa']] = float(v['delta'])
        if v['label'] == 'res106' and role(v['name']) == 'IRG':
            d5[v['name']]['_ref'] = v['ref_aa']
    p5 = defaultdict(lambda: defaultdict(list))
    for n, d in d5.items():
        ref = d['_ref']
        if ref not in 'ED':
            continue
        swap = 'D' if ref == 'E' else 'E'
        p5[ref][genus(n)].append(d[swap] - np.mean([d['A'], d['Q']]))
    out['P5'] = {}
    for t in ('E', 'D'):
        gm = genus_median(p5[t])
        out['P5'][t] = dict(n_genera=len(gm), median=float(np.median(list(gm.values()))) if gm else None,
                            frac_genera_positive=float(np.mean([x > 0 for x in gm.values()])) if gm else None)
    out['P5']['pass_'] = all((out['P5'][t]['median'] or -1) > 0 for t in ('E', 'D'))

    # P6 (A4): d159 vs median of random codons' mean missense
    mm = defaultdict(lambda: defaultdict(list)); lab_of = {}
    for v in var:
        if role(v['name']) == 'IRG' and v['cls'] == 'missense':
            mm[v['name']][int(v['res_idx'])].append(float(v['delta'])); lab_of[(v['name'], int(v['res_idx']))] = v['label']
    p6 = defaultdict(list)
    for n, d in mm.items():
        k159 = [i for i in d if lab_of[(n, i)] == 'res159']; rnd = [np.mean(d[i]) for i in d if lab_of[(n, i)] == 'random']
        if k159 and rnd:
            p6[genus(n)].append(np.mean(d[k159[0]]) - np.median(rnd))
    gm6 = genus_median(p6); f6 = float(np.mean([x < 0 for x in gm6.values()])) if gm6 else None
    out['P6'] = dict(n_genera=len(gm6), frac=f6, pass_=(f6 or 0) >= 0.7)

    # checks
    fd = np.array([float(v['fwd_delta']) for v in var]); dd = np.array([float(v['delta']) for v in var])
    out['check_strand_rank_corr'] = float(spearmanr(fd, dd).statistic)
    out['mean_certainty_by_role'] = {r: float(np.mean([cert[n][1:].mean() for n in genes if role(n) == r]))
                                     for r in sorted({role(n) for n in genes})}
    json.dump(out, open(R / f'readout_{a.tag}.json', 'w'), indent=1, default=float)
    if not a.keep_names: np.savez(R / 'certainty.npz', **{k: v for k, v in cert.items()}, **{f'pct::{k}': v for k, v in pct.items()})
    print(json.dumps(out, indent=1, default=float))


if __name__ == '__main__':
    main()
