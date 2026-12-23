#!/usr/bin/env python
"""A13 (docs/predictions_2026-12-22_baseline.md): alignment-conservation baseline.
B1 per-residue Spearman (Evo 2 certainty vs conservation) in IRGs; B2 P3 / P4b / P6-analogue with
conservation percentiles; Evo 2 P4b re-run on the same controls. Writes results/baseline/."""
import csv, json, subprocess, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr, mannwhitneyu
sys.path.insert(0, str(Path(__file__).parent))
from analyze_full import certainty  # noqa
from build_panel import irg_keys  # noqa

R = Path('results/baseline'); R.mkdir(parents=True, exist_ok=True)
AA = 'ACDEFGHIKLMNPQRSTVWY'


def read_fasta(p):
    out, n = {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; out[n] = ''
        elif n: out[n] += l.strip().upper()
    return out


def henikoff(rows):
    ids = list(rows); L = len(rows[ids[0]]); w = np.zeros(len(ids))
    for c in range(L):
        col = [rows[i][c] for i in ids]; cnt = defaultdict(int)
        for a in col: cnt[a] += 1
        r = len(cnt)
        for j, a in enumerate(col): w[j] += 1 / (r * cnt[a])
    w /= w.sum()
    return dict(zip(ids, w))


def column_scores(rows):
    """alignment column -> conservation, or None if weighted gap fraction > 0.5."""
    w = henikoff(rows); ids = list(rows); L = len(rows[ids[0]]); out = []
    for c in range(L):
        f = defaultdict(float); gap = 0.0
        for i in ids:
            a = rows[i][c]
            if a in AA: f[a] += w[i]
            else: gap += w[i]
        if gap > 0.5 or not f: out.append(None); continue
        tot = sum(f.values()); p = np.array([v / tot for v in f.values()])
        H = float(-(p * np.log(p)).sum())
        out.append((1 - H / np.log(20)) * (1 - gap))
    return out


def per_residue(row, scores):
    """residue index -> conservation (None if column unscored)."""
    out, k = {}, -1
    for c, ch in enumerate(row):
        if ch != '-':
            k += 1; out[k] = scores[c]
    return out


def pct_of(cons, i):
    """Same formula as analyze_full.certainty, over scored residues, residue 0 excluded."""
    v = np.array([x for j, x in cons.items() if j >= 1 and x is not None])
    if cons.get(i) is None or len(v) < 2: return None
    c = cons[i]
    return float(100 * ((v < c).sum() + 0.5 * ((v == c).sum() - 1)) / (len(v) - 1))


def gmed(d):
    return {k: float(np.median(v)) for k, v in d.items() if v}


def mw(xi, xc):
    o = dict(irg_genera=len(xi), ctrl_genera=len(xc), irg_median=round(float(np.median(list(xi.values()))), 1),
             ctrl_median=round(float(np.median(list(xc.values()))), 1))
    p = float(mannwhitneyu(list(xi.values()), list(xc.values()), alternative='greater').pvalue)
    o['p_one_sided'] = p
    o['verdict'] = ('too few control genera' if len(xc) < 30 else 'PASS' if p < 0.01 else
                    'FAIL, opposite direction' if o['ctrl_median'] > o['irg_median'] else 'FAIL, no clear difference')
    return o


def main():
    genes = {g['name']: g for g in csv.DictReader(open('data/windows_full/genes.tsv'), delimiter='\t')}
    fp = np.load('results/full/merged/fastpass.npz')
    prot = read_fasta('data/windows_full/prot.fa')
    # IRG alignment
    aln = read_fasta('data/align/full_irg.aln')
    irg_rows = {k: v for k, v in aln.items() if not k.startswith('Irga6')}
    irg_scores = column_scores(irg_rows)
    ki = irg_keys('data/align/full_irg.aln')
    irg = [n for n, g in genes.items() if g['role'] == 'IRG' and g['protein_id'] in irg_rows]
    mismatch = sum(irg_rows[genes[n]['protein_id']].replace('-', '') != prot[n] for n in irg)
    print('IRGs in alignment:', len(irg), '| sequence mismatches vs prot.fa:', mismatch)

    # B1
    rho_gene, rho_gen = {}, defaultdict(list)
    cons_irg, evo_irg = {}, {}
    for n in irg:
        cons = per_residue(irg_rows[genes[n]['protein_id']], irg_scores); cons_irg[n] = cons
        c, p = certainty(fp, genes[n]); evo_irg[n] = p
        idx = [i for i in range(1, len(c)) if cons.get(i) is not None]
        r = spearmanr([c[i] for i in idx], [cons[i] for i in idx]).correlation
        rho_gene[n] = float(r); rho_gen[genes[n]['genus']].append(float(r))
    gm = gmed(rho_gen); v = list(rho_gene.values())
    b1 = dict(n_genes=len(v), median_gene=round(float(np.median(v)), 3), iqr=[round(float(np.percentile(v, 25)), 3), round(float(np.percentile(v, 75)), 3)],
              n_genera=len(gm), median_of_genus_medians=round(float(np.median(list(gm.values()))), 3))
    m = b1['median_of_genus_medians']
    b1['verdict'] = 'close agreement' if m >= 0.6 else 'partial agreement' if m >= 0.3 else 'weak agreement'

    # B2: P3, res106, P6 analogue on IRGs
    p3, r106, r159 = defaultdict(list), defaultdict(list), defaultdict(list)
    keyrow = []
    for n in irg:
        k = ki.get(genes[n]['protein_id'], {}); cons = cons_irg[n]; g = genes[n]['genus']
        lab = {l: i for i, (l, _) in k.items()}
        vals = [pct_of(cons, lab[x]) for x in ('Ploop_K', 'G3_D', 'G3_G') if x in lab]
        vals = [x for x in vals if x is not None]
        if vals: p3[g].append(float(np.median(vals)))
        if 'res106' in lab and pct_of(cons, lab['res106']) is not None: r106[g].append(pct_of(cons, lab['res106']))
        if 'res159' in lab and pct_of(cons, lab['res159']) is not None: r159[g].append(pct_of(cons, lab['res159']))
        for l in ('Ploop_K', 'switchI_T', 'res106', 'G3_D', 'G3_G', 'res159'):
            if l in lab:
                keyrow.append(dict(name=n, genus=g, label=l, idx=lab[l], aa=prot[n][lab[l]],
                                   evo2_pct=round(float(evo_irg[n][lab[l]]), 1),
                                   cons_pct=None if pct_of(cons, lab[l]) is None else round(pct_of(cons, lab[l]), 1)))
    g3 = gmed(p3); g159 = gmed(r159)
    f3 = float(np.mean([x >= 90 for x in g3.values()])); f6 = float(np.mean([x > 50 for x in g159.values()]))
    b2 = dict(P3=dict(n_genera=len(g3), frac=round(f3, 3), verdict='PASS' if f3 >= 0.8 else 'FAIL', evo2='PASS (105/105)'),
              P6_analogue=dict(n_genera=len(g159), frac=round(f6, 3), verdict='PASS' if f6 >= 0.7 else 'FAIL',
                               evo2='PASS narrow (72%, missense cost); 65% in the close-relatives check'))

    # controls: family alignments F01-F06, anchors from A12
    seqs = read_fasta('data/r106/controls.faa')
    ctrl = list(csv.DictReader(open('data/r106/controls.tsv'), delimiter='\t'))
    fams = defaultdict(list)
    for c in ctrl: fams[c['family']].append(c['protein_id'])
    anchors = {r['protein_id']: r for r in csv.DictReader(open('results/p4b/anchors.tsv'), delimiter='\t')}
    cc, ce, crow = defaultdict(list), defaultdict(list), []
    for fam in sorted(f for f in fams if len(fams[f]) >= 10):
        fa = R / f'aln_{fam}.in.faa'
        with open(fa, 'w') as fh:
            for p in fams[fam]: fh.write(f'>{p}\n{seqs[p]}\n')
        out = subprocess.run(['mafft', '--auto', '--quiet', str(fa)], capture_output=True, text=True).stdout
        (R / f'aln_{fam}.fasta').write_text(out)
        rows = {}; nm = None
        for l in out.split('\n'):
            if l.startswith('>'): nm = l[1:].split()[0]; rows[nm] = ''
            elif nm: rows[nm] += l.strip().upper()
        sc = column_scores(rows)
        for p in fams[fam]:
            a = anchors[p]
            if a['status'] != 'anchored': continue
            i = int(a['thr']) + 4; cons = per_residue(rows[p], sc); cp = pct_of(cons, i)
            ep = float(certainty(fp, genes[a['name']])[1][i])
            crow.append(dict(protein_id=p, genus=a['genus'], family=fam, idx=i, aa=seqs[p][i], cons_pct=cp, evo2_pct=round(ep, 1)))
            if cp is not None:
                cc[a['genus']].append(cp); ce[a['genus']].append(ep)
    xi_c = gmed(r106)
    xi_e = gmed({g: [float(evo_irg[n][lab]) for n in irg if genes[n]['genus'] == g
                     for lab in [i for i, (l, _) in ki.get(genes[n]['protein_id'], {}).items() if l == 'res106']] for g in {genes[n]['genus'] for n in irg}})
    b2['P4b_conservation'] = mw(xi_c, gmed(cc)); b2['P4b_conservation']['n_ctrl'] = sum(len(v) for v in cc.values())
    b2['P4b_evo2_same_controls'] = mw(xi_e, gmed(ce)); b2['P4b_evo2_same_controls']['n_ctrl'] = sum(len(v) for v in ce.values())
    b2['P4b_conservation']['families'] = sorted({r['family'] for r in crow if r['cons_pct'] is not None})

    ro = dict(B1=b1, B2=b2)
    json.dump(ro, open(R / 'readout.json', 'w'), indent=1)
    for name, rows in (('irg_key_residues.tsv', keyrow), ('ctrl_anchored.tsv', crow)):
        with open(R / name, 'w') as fh:
            w = csv.DictWriter(fh, list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
    with open(R / 'irg_rho.tsv', 'w') as fh:
        fh.write('name\tgenus\trho\n')
        for n, r in rho_gene.items(): fh.write(f"{n}\t{genes[n]['genus']}\t{r:.4f}\n")
    print(json.dumps(ro, indent=1))


if __name__ == '__main__':
    main()
