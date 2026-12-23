"""A17 readout: DefensePredictor scores on the 217 IRG genomes. Rules: docs/predictions_2026-12-23_defensepredictor.md.
Usage: python -I scripts/defense4_analyze.py --d data/defense2/chimera --d3 data/defense3 --pred data/defense4/pred"""
import argparse, csv, glob, gzip, json, random
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import mannwhitneyu

SEED = 20261223; CUT = 4.0
R = Path('results/defense4'); R.mkdir(parents=True, exist_ok=True)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--d', required=True); ap.add_argument('--d3', required=True)
    ap.add_argument('--pred', required=True); ap.add_argument('--perms', type=int, default=10000)
    a = ap.parse_args(); D = Path(a.d); D3 = Path(a.d3)
    log = open(R / 'stdout.txt', 'w')
    def say(*x):
        s = ' '.join(str(y) for y in x); print(s); log.write(s + '\n'); log.flush()
    gg = {r['assembly']: r['gtdb_genus'] for r in csv.DictReader(open('data/defense2/irg_genome_genus.tsv'), delimiter='\t')}
    nrep = Counter(r['gtdb_genus'] for r in csv.DictReader(open('data/defense2/genus_reps.tsv'), delimiter='\t'))
    genes = {}; by_contig = defaultdict(dict); s1pos = {}
    for r in csv.DictReader(open(D / 'genes.tsv'), delimiter='\t'):
        r['idx'] = int(r['idx']); genes[r['gene']] = r; by_contig[(r['assembly'], r['contig'])][r['idx']] = r['gene']
        s1pos[(r['assembly'], r['contig'], int(r['start1']))] = r['gene']
    def neigh(gid, k):
        g = genes[gid]; c = by_contig[(g['assembly'], g['contig'])]
        return [c[i] for i in range(g['idx'] - k, g['idx'] + k + 1) if i != g['idx'] and i in c]
    loci = list(csv.DictReader(open(D / 'irg_loci.tsv'), delimiter='\t'))
    s1 = {r['irg_name']: r for r in csv.DictReader(open('results/defense2/loci.tsv'), delimiter='\t')}
    matched = defaultdict(list)
    for r in csv.DictReader(open('results/defense2/matched.tsv'), delimiter='\t'): matched[r['irg_name']].append(r['matched_gene'])
    partner = {r['member'] for r in csv.DictReader(open('results/defense2/partner_families.tsv'), delimiter='\t')
               if r['family_rep'] == 'GCF_900108945.1|NZ_FNYE01000023.1_72'}
    prim = set()
    for asm in {g['assembly'] for g in genes.values()}:
        for f in glob.glob(str(D / 'df' / asm / '*defense_finder_genes.tsv')):
            for r in csv.DictReader(open(f), delimiter='\t'): prim.add(f"{asm}|{r['hit_id']}")
        for f in glob.glob(str(D / 'padloc' / asm / '*_padloc.csv')):
            for r in csv.DictReader(open(f)):
                if r['system'] != 'DMS_other' and not r['system'].startswith('PDC-'): prim.add(f"{asm}|{r['target.name']}")
    # housekeeping genes (2a), mapped as in Stage 2A
    win = {r['locus']: r for r in csv.DictReader(open('results/exp2a/loci.tsv'), delimiter='\t') if r['kind'] == 'HK'}
    hk = set()
    for r in csv.DictReader(open('results/exp2a/genes_in_windows.tsv'), delimiter='\t'):
        L = win.get(r['locus'])
        if L and r['gene'] == L['focal_gene']:
            g = s1pos.get((L['assembly'], L['contig'], int(r['start1']) + int(L['win_start0'])))
            if g: hk.add(g)
    # scores
    lo = {}
    for f in glob.glob(str(Path(a.pred) / '*.csv')):
        asm = Path(f).stem
        for r in csv.DictReader(open(f)): lo[f"{asm}|{r['product_accession']}"] = float(r['mean_log_odds'])
    say(f'scored genes {len(lo)} of {len(genes)}; genomes {len(glob.glob(str(Path(a.pred) / "*.csv")))}')
    out = {}
    # readability
    dv = np.array([lo[g] for g in prim if g in lo]); ov = np.array([v for g, v in lo.items() if g not in prim])
    U = mannwhitneyu(dv, ov, alternative='two-sided').statistic; auc = U / (len(dv) * len(ov))
    hv = np.array([lo[g] for g in hk if g in lo])
    out['readability'] = dict(auroc=round(float(auc), 4), readable=bool(auc >= 0.80), n_defense=len(dv), n_other=len(ov),
                              defense_called=round(float((dv >= CUT).mean()), 4), other_called=round(float((ov >= CUT).mean()), 4),
                              housekeeping_n=len(hv), housekeeping_called=round(float((hv >= CUT).mean()), 4) if len(hv) else None,
                              defense_median=round(float(np.median(dv)), 2), other_median=round(float(np.median(ov)), 2))
    say('readability:', out['readability'])

    base = []
    for L in loci:
        r1 = s1[L['irg_name']]; m = matched[L['irg_name']]
        if int(r1['n_reps_genus']) < 5 or len(m) < 3: continue
        base.append(dict(name=L['irg_name'], gene=L['gene'], genus=r1['genus'], type=r1['type'], irg_def=r1['irg_def'] == 'True', m=m))
    def clean2(g): return not any(n in prim for n in neigh(g, 2))

    def bar(rows, perms=a.perms):
        gens = sorted({r['genus'] for r in rows}); gi = {g: i for i, g in enumerate(gens)}; G = len(gens)
        arrs = [np.array([r['f']] + r['mv'], dtype=float) for r in rows]; gidx = np.array([gi[r['genus']] for r in rows])
        tot = np.array([x.sum() for x in arrs]); ln = np.array([len(x) for x in arrs]); cnt = np.bincount(gidx, None, G)
        def R_of(fv):
            ir = np.bincount(gidx, fv, G) / cnt; nr = np.bincount(gidx, tot - fv, G) / np.bincount(gidx, ln - 1, G)
            return (ir.mean() / nr.mean()) if nr.mean() > 0 else float('inf'), ir.mean(), nr.mean()
        f0 = np.array([x[0] for x in arrs]); Robs, ir, nr = R_of(f0)
        offs = np.concatenate([[0], np.cumsum(ln)[:-1]]); flat = np.concatenate(arrs); rng = np.random.default_rng(SEED); ge = 0
        for _ in range(perms):
            j = (rng.random(len(arrs)) * ln).astype(int); fv = flat[offs + j]
            Rp = R_of(fv)[0]
            if (Rp >= Robs - 1e-12) if np.isfinite(Robs) else (R_of(fv)[1] >= ir - 1e-12): ge += 1
        return dict(n_loci=len(rows), n_genera=G, irg_share=round(float(ir), 4), matched_share=round(float(nr), 4),
                    R=round(float(Robs), 3) if np.isfinite(Robs) else 'inf', p=round((1 + ge) / (perms + 1), 5), n_matched=int((ln - 1).sum()))
    def gmean(rows, key):
        bg = defaultdict(list)
        for r in rows: bg[r['genus']].append(r[key])
        return float(np.mean([np.mean(v) for v in bg.values()]))

    prim_rows, drop = [], Counter()
    for r in base:
        if r['gene'] not in lo: drop['IRG unscored'] += 1; continue
        if not clean2(r['gene']): drop['IRG has a defense gene within 2'] += 1; continue
        mm = [x for x in r['m'] if x in lo and clean2(x)]
        if not mm: drop['no clean matched gene'] += 1; continue
        prim_rows.append(dict(genus=r['genus'], f=lo[r['gene']] >= CUT, mv=[lo[x] >= CUT for x in mm], irg_lo=lo[r['gene']],
                              m_lo=float(np.mean([lo[x] for x in mm])), type=r['type'], irg_def=r['irg_def']))
    b = bar(prim_rows)
    Rv = b['R'] if b['R'] != 'inf' else float('inf')
    v = 'PASS' if Rv >= 2 and b['p'] < 0.01 else 'NEGATIVE' if Rv <= 1.5 else 'INCONCLUSIVE'
    if v == 'PASS' and b['irg_share'] >= 0.25: v = 'PASS (strong)'
    if not out['readability']['readable']: v = 'NOT READ (run failed readability)'
    b.update(verdict=v, dropped=dict(drop), irg_mean_lo=round(gmean(prim_rows, 'irg_lo'), 3), matched_mean_lo=round(gmean(prim_rows, 'm_lo'), 3))
    diffs = defaultdict(list)
    for r in prim_rows: diffs[r['genus']].append(r['irg_lo'] - r['m_lo'])
    b['paired_diff_genus_mean'] = round(float(np.mean([np.mean(x) for x in diffs.values()])), 3)
    out['primary'] = b; say('PRIMARY (no defense gene within 2):', b)

    allr = [dict(genus=r['genus'], f=lo[r['gene']] >= CUT, mv=[lo[x] >= CUT for x in r['m'] if x in lo]) for r in base if r['gene'] in lo]
    out['all_loci'] = bar([r for r in allr if r['mv']], perms=2000); say('all loci (no filter):', out['all_loci'])
    irl = {L['gene']: lo.get(L['gene']) for L in loci}
    vals = np.array([x for x in irl.values() if x is not None])
    out['irg_distribution'] = dict(n=len(vals), q25=round(float(np.percentile(vals, 25)), 2), median=round(float(np.median(vals)), 2),
                                   q75=round(float(np.percentile(vals, 75)), 2), max=round(float(vals.max()), 2),
                                   share_ge0=round(float((vals >= 0).mean()), 3), share_ge4=round(float((vals >= CUT).mean()), 3))
    say('IRG log-odds distribution (all 226):', out['irg_distribution'])
    def grp(pred):
        x = [lo[L['gene']] for L in loci if L['gene'] in lo and pred(L)]
        return dict(n=len(x), median=round(float(np.median(x)), 2) if x else None, share_ge4=round(float(np.mean([y >= CUT for y in x])), 3) if x else None)
    out['by_type'] = {t: grp(lambda L, t=t: s1[L['irg_name']]['type'] == t) for t in ('D', 'E')}
    out['by_neighbourhood'] = {'defense within 10': grp(lambda L: s1[L['irg_name']]['irg_def'] == 'True'),
                               'no defense within 10': grp(lambda L: s1[L['irg_name']]['irg_def'] != 'True')}
    pv = [lo[g] for g in partner if g in lo]
    out['partner'] = dict(n=len(pv), median=round(float(np.median(pv)), 2), share_ge4=round(float(np.mean([y >= CUT for y in pv])), 3))
    say('by type:', out['by_type']); say('by neighbourhood:', out['by_neighbourhood']); say('partner:', out['partner'])
    # rare GTPase comparators, recomputed as in A16 T2
    gtp = set(l.split()[0] for l in open(D3 / 'hmm_gtp.domtbl') if not l.startswith('#'))
    fam, nsp = {}, {}
    for f in glob.glob(str(D / 'clu' / '*_cluster.tsv.gz')):
        members = defaultdict(list)
        for l in gzip.open(f, 'rt'):
            rep, m = l.rstrip('\n').split('\t'); members[rep].append(m)
        for rep, ms in members.items():
            sp = len({m.split('|')[0] for m in ms})
            for m in ms:
                if m in genes: fam[m] = rep; nsp[m] = sp
    irg_genes = {L['gene'] for L in loci}; irg_fams = defaultdict(set); lbg = defaultdict(list)
    for L in loci:
        if L['gene'] in fam:
            irg_fams[gg[L['assembly']]].add(fam[L['gene']])
            if int(s1[L['irg_name']]['n_reps_genus']) >= 5: lbg[gg[L['assembly']]].append(L['gene'])
    comp = []
    for g in gtp:
        if g not in genes or g not in fam: continue
        gn = gg[genes[g]['assembly']]
        if gn not in lbg or g in irg_genes or fam[g] in irg_fams[gn] or g in partner or g in prim: continue
        if nsp[g] <= max(1, 1.5 * max(nsp[x] for x in lbg[gn])): comp.append(g)
    cv = [lo[g] for g in comp if g in lo]
    out['rare_gtpases'] = dict(n=len(cv), median=round(float(np.median(cv)), 2), share_ge4=round(float(np.mean([y >= CUT for y in cv])), 3))
    dyn = set(l.split()[0] for l in open(D3 / 'hmm_gtp.domtbl') if not l.startswith('#') and l.split()[3] == 'Dynamin_N')
    dv2 = [lo[g] for g in comp if g in lo and g in dyn]
    out['rare_gtpases']['dynamin_like'] = dict(n=len(dv2), median=round(float(np.median(dv2)), 2) if dv2 else None,
                                               share_ge4=round(float(np.mean([y >= CUT for y in dv2])), 3) if dv2 else None)
    ev = []
    for f in glob.glob(str(D / 'df' / '*' / '*defense_finder_genes.tsv')):
        asm = Path(f).parent.name
        ev += [lo[f"{asm}|{r['hit_id']}"] for r in csv.DictReader(open(f), delimiter='\t') if r['type'] == 'Eleos' and f"{asm}|{r['hit_id']}" in lo]
    out['eleos_genes'] = dict(n=len(ev), median=round(float(np.median(ev)), 2) if ev else None,
                              share_ge4=round(float(np.mean([y >= CUT for y in ev])), 3) if ev else None)
    say('Eleos genes in these genomes:', out['eleos_genes'])
    say('rare GTPase comparators:', out['rare_gtpases'])
    json.dump(out, open(R / 'readout.json', 'w'), indent=1, default=str)
    with open(R / 'irg_scores.tsv', 'w') as fh:
        fh.write('gene\tgenus\ttype\tdefense_within_10\tdefense_within_2\tlog_odds\n')
        for L in loci:
            r1 = s1[L['irg_name']]
            fh.write(f"{L['gene']}\t{r1['genus']}\t{r1['type']}\t{r1['irg_def']}\t{not clean2(L['gene'])}\t{lo.get(L['gene'])}\n")
    say('== done')


if __name__ == '__main__':
    main()
