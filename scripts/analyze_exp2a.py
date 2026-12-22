#!/usr/bin/env python
"""Experiment 2a readout (amendment A9a). Written before any tool output was read.

Inputs: the exp2a output dir (loci.tsv, genes_in_windows.tsv, df/<locus>/*genes.tsv,
padloc/<locus>/*_padloc.csv, genomad/*_summary/*_virus_summary.tsv and *_plasmid_summary.tsv),
genes.tsv + prot.fa + IRG alignment (for the Glu/Asp type at Irga6 106).
"""
import argparse, csv, glob, json, os, sys
from collections import defaultdict, Counter
from pathlib import Path
import numpy as np
from scipy.stats import wilcoxon

sys.path.insert(0, str(Path(__file__).parent))
from build_panel import irg_keys  # noqa: E402

PRIOR_PLANNED_P = {'P4': 1.0, 'E3a': 1.0, 'E3b': 1.0}


def holm(ps):
    keys = sorted(ps, key=ps.get); m = len(keys); adj, run = {}, 0.0
    for r, k in enumerate(keys):
        run = max(run, min(1.0, (m - r) * ps[k])); adj[k] = run
    return adj


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--res', required=True); ap.add_argument('--windows', required=True)
    ap.add_argument('--aln-irg', required=True)
    a = ap.parse_args(); R = Path(a.res)
    loci = list(csv.DictReader(open(R / 'loci.tsv'), delimiter='\t'))
    gpos = {r['gene']: (int(r['start1']), int(r['end'])) for r in csv.DictReader(open(R / 'genes_in_windows.tsv'), delimiter='\t')}
    # DefenseFinder: genes in any system
    df_genes, df_sys = set(), defaultdict(list)
    df_done = 0
    for d in glob.glob(str(R / 'df' / 'L*')):
        if not os.path.isdir(d): continue
        df_done += os.path.exists(f'{d}/done')
        for f in glob.glob(f'{d}/*defense_finder_genes.tsv'):
            for r in csv.DictReader(open(f), delimiter='\t'):
                df_genes.add(r['hit_id']); df_sys[os.path.basename(d)].append(r.get('type') or r.get('model_fqn', '').split('/')[-2])
    # PADLOC: genes in systems, DMS_other separately
    pl_genes, pl_dms, pl_sys = set(), set(), defaultdict(list)
    pl_done = 0
    for d in glob.glob(str(R / 'padloc' / 'L*')):
        if not os.path.isdir(d): continue
        pl_done += os.path.exists(f'{d}/done')
        for f in glob.glob(f'{d}/*_padloc.csv'):
            for r in csv.DictReader(open(f)):
                if r['system'] == 'DMS_other': pl_dms.add(r['target.name'])
                else: pl_genes.add(r['target.name']); pl_sys[os.path.basename(d)].append(r['system'])
    # geNomad
    prov, whole = defaultdict(list), set()
    for f in glob.glob(str(R / 'genomad' / '*_summary' / '*_virus_summary.tsv')):
        for r in csv.DictReader(open(f), delimiter='\t'):
            nm = r['seq_name']
            if '|provirus' in nm:
                s, e = r['coordinates'].split('-'); prov[nm.split('|')[0]].append((int(s), int(e)))
            else:
                whole.add(nm)
    for f in glob.glob(str(R / 'genomad' / '*_summary' / '*_plasmid_summary.tsv')):
        for r in csv.DictReader(open(f), delimiter='\t'):
            whole.add(r['seq_name'].split('|')[0])

    def mobile(lid, g):
        if lid in whole: return True
        s, e = gpos[g]; mid = (s + e) / 2
        return any(x0 <= mid <= x1 for x0, x1 in prov.get(lid, []))

    # Glu/Asp type of each IRG at Irga6 106
    genes = {g['name']: g for g in csv.DictReader(open(Path(a.windows) / 'genes.tsv'), delimiter='\t')}
    prot, n = {}, None
    for l in open(Path(a.windows) / 'prot.fa'):
        if l.startswith('>'): n = l[1:].strip(); prot[n] = ''
        else: prot[n] += l.strip()
    ki = irg_keys(a.aln_irg)
    def irg_type(name):
        k = [i for i, (lab, _) in ki.get(genes[name]['protein_id'], {}).items() if lab == 'res106']
        return prot[name][k[0]] if k else '?'

    rows = []
    for L in loci:
        nb = [x for x in L['neighbors'].split(',') if x]
        if not nb: continue
        d = [g in df_genes or g in pl_genes for g in nb]
        d2 = [g in df_genes or g in pl_genes or g in pl_dms for g in nb]
        m = [mobile(L['locus'], g) for g in nb]
        rows.append(dict(locus=L['locus'], genus=L['genus'], kind=L['kind'], name=L['focal_name'], n_neigh=len(nb),
                         defense=float(np.mean(d)), defense_dms=float(np.mean(d2)), mobile=float(np.mean(m)),
                         any_defense=any(d), irg_type=irg_type(L['focal_name']) if L['kind'] == 'IRG' else '',
                         systems=sorted(set(df_sys.get(L['locus'], []) + pl_sys.get(L['locus'], [])))))

    def gm(kind, key, filt=lambda r: True):
        g = defaultdict(list)
        for r in rows:
            if r['kind'] == kind and filt(r): g[r['genus']].append(r[key])
        return {k: float(np.mean(v)) for k, v in g.items()}

    def paired(k1, k2, key, filt=lambda r: True):
        x, y = gm(k1, key, filt), gm(k2, key)
        both = sorted(set(x) & set(y))
        dif = [x[k] - y[k] for k in both]
        p = float(wilcoxon(dif, alternative='greater').pvalue) if len(both) >= 5 and any(dif) else 1.0
        return dict(n_genera=len(both), median_diff=float(np.median(dif)) if dif else None,
                    mean_a=float(np.mean([x[k] for k in both])) if both else None,
                    mean_b=float(np.mean([y[k] for k in both])) if both else None, p_one_sided=p)

    out = {'tool_runs': dict(windows=len(loci), defensefinder_done=df_done, padloc_done=pl_done,
                             genomad_whole_windows=len(whole), genomad_proviruses=sum(len(v) for v in prov.values()))}
    out['2a-D'] = paired('IRG', 'RANDOM', 'defense'); out['2a-M'] = paired('IRG', 'RANDOM', 'mobile')
    adj = holm({**PRIOR_PLANNED_P, '2a-D': out['2a-D']['p_one_sided'], '2a-M': out['2a-M']['p_one_sided']})
    for k in ('2a-D', '2a-M'):
        out[k]['holm_p'] = adj[k]
        out[k]['verdict'] = 'positive' if adj[k] < 0.01 and (out[k]['median_diff'] or 0) > 0 else 'negative'
    out['exploratory'] = {
        'IRG_vs_HK_defense': paired('IRG', 'HK', 'defense'), 'IRG_vs_HK_mobile': paired('IRG', 'HK', 'mobile'),
        'CTRL_vs_RANDOM_defense': paired('CTRL', 'RANDOM', 'defense'), 'CTRL_vs_RANDOM_mobile': paired('CTRL', 'RANDOM', 'mobile'),
        'IRG_vs_RANDOM_defense_with_DMS_other': paired('IRG', 'RANDOM', 'defense_dms'),
        'Glu_type_vs_RANDOM_defense': paired('IRG', 'RANDOM', 'defense', lambda r: r['irg_type'] == 'E'),
        'Asp_type_vs_RANDOM_defense': paired('IRG', 'RANDOM', 'defense', lambda r: r['irg_type'] == 'D'),
        'frac_loci_with_defense_gene': {k: float(np.mean([r['any_defense'] for r in rows if r['kind'] == k]))
                                        for k in ('IRG', 'HK', 'RANDOM', 'CTRL')},
        'systems_next_to_IRGs': Counter(s for r in rows if r['kind'] == 'IRG' for s in r['systems']).most_common(25)}
    gen_any = defaultdict(bool)
    for L in loci:
        gen_any[L['genus']] |= bool(df_sys.get(L['locus']))
    out['positive_control_frac_genera_with_DF_system'] = float(np.mean(list(gen_any.values())))
    with open(R / 'exp2a_loci_scores.tsv', 'w') as fh:
        keys = ['locus', 'genus', 'kind', 'name', 'irg_type', 'n_neigh', 'defense', 'defense_dms', 'mobile', 'any_defense', 'systems']
        fh.write('\t'.join(keys) + '\n')
        for r in rows: fh.write('\t'.join(str(r[k]) if k != 'systems' else ';'.join(r[k]) for k in keys) + '\n')
    json.dump(out, open(R / 'readout_exp2a.json', 'w'), indent=1)
    print(json.dumps(out, indent=1)[:4000])


if __name__ == '__main__':
    main()
