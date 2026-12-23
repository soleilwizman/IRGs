#!/usr/bin/env python
"""A15 Stage 2A (docs/predictions_2026-12-23_defense_stage2.md): neighbourhood conservation across species within a
genus, IRG families vs the families of their Stage 1 matched genes; housekeeping GTPase families as a reference.
Gene order from prodigal-style ids (contig_index) in the per-genus MMseqs2 cluster tables. Writes results/defense2/stage2a_*."""
import argparse, csv, gzip, json, random
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.stats import wilcoxon

R = Path('results/defense2'); K = 10; MINAV = 10; SEED = 20261223; HK_CAP = 200


def split_id(m):
    g, pid = m.split('|', 1); c, n = pid.rsplit('_', 1)
    return g, c, int(n)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--d', required=True); a = ap.parse_args(); D = Path(a.d)
    gg = {r['assembly']: r['gtdb_genus'] for r in csv.DictReader(open('data/defense2/irg_genome_genus.tsv'), delimiter='\t')}
    loci = {r['gene']: r for r in csv.DictReader(open(R / 'loci.tsv'), delimiter='\t')}
    prim = [r for r in loci.values() if int(r['n_reps_genus']) >= 5 and int(r['n_matched']) >= 3]
    matched = defaultdict(list)
    for r in csv.DictReader(open(R / 'matched.tsv'), delimiter='\t'): matched[r['irg_gene']].append(r['matched_gene'])
    # housekeeping focal genes from 2a, mapped to Stage 1 calls by contig + begin coordinate
    s1 = {}
    for r in csv.DictReader(open(D / 'genes.tsv'), delimiter='\t'): s1[(r['assembly'], r['contig'], int(r['start1']))] = r['gene']
    win = {}
    for r in csv.DictReader(open('results/exp2a/loci.tsv'), delimiter='\t'):
        if r['kind'] == 'HK': win[r['locus']] = r
    hk = {}
    for r in csv.DictReader(open('results/exp2a/genes_in_windows.tsv'), delimiter='\t'):
        L = win.get(r['locus'])
        if L and r['gene'] == L['focal_gene']:
            g = s1.get((L['assembly'], L['contig'], int(r['start1']) + int(L['win_start0'])))
            if g: hk[g] = gg[L['assembly']]
    by_genus = defaultdict(list)
    for r in prim: by_genus[r['genus']].append(r)
    out_g, fam_rows = [], []
    for genus in sorted(by_genus):
        f = D / 'clu' / f'{genus}_cluster.tsv.gz'
        fam, members, pos = {}, defaultdict(list), defaultdict(dict)
        for l in gzip.open(f, 'rt'):
            rep, m = l.rstrip('\n').split('\t'); fam[m] = rep; members[rep].append(m)
            g, c, n = split_id(m); pos[(g, c)][n] = m

        def avail(m):
            g, c, n = split_id(m); p = pos[(g, c)]
            return sum((n + k) in p for k in range(-K, K + 1) if k)

        def nset(m, F):
            g, c, n = split_id(m); p = pos[(g, c)]
            return {fam[p[n + k]] for k in range(-K, K + 1) if k and (n + k) in p and fam[p[n + k]] != F}

        def C(F, cap=None, rng=None):
            best = {}
            for m in sorted(members[F]):  # sorted: a tie keeps the smallest id
                sp = m.split('|', 1)[0]; av = avail(m)
                if sp not in best or av > best[sp][0]: best[sp] = (av, m)
            copies = sorted(m for av, m in best.values() if av >= MINAV)
            if cap and len(copies) > cap: copies = sorted(rng.sample(copies, cap))
            if len(copies) < 3: return None, len(copies)
            sets = [nset(m, F) for m in copies]
            js = [len(x & y) / len(x | y) if (x | y) else 0.0 for x, y in combinations(sets, 2)]
            return float(np.mean(js)), len(copies)

        irg_f = defaultdict(list)
        for r in by_genus[genus]:
            if r['gene'] in fam: irg_f[fam[r['gene']]].append(r['type'])
        mf = {fam[x] for r in by_genus[genus] for x in matched[r['gene']] if x in fam}
        ci = {F: C(F) for F in irg_f}; cm = {F: C(F) for F in mf}
        hkf = {fam[g] for g, gn in hk.items() if gn == genus and g in fam}
        ch = {F: C(F, HK_CAP, random.Random(f'{SEED}:{genus}:{F}')) for F in hkf}
        for F, (c, n) in ci.items(): fam_rows.append(dict(genus=genus, kind='IRG', family=F, type='/'.join(sorted(set(irg_f[F]))), C=c, copies=n))
        for F, (c, n) in cm.items(): fam_rows.append(dict(genus=genus, kind='MATCHED', family=F, type='', C=c, copies=n))
        for F, (c, n) in ch.items(): fam_rows.append(dict(genus=genus, kind='HK', family=F, type='', C=c, copies=n))
        si = [c for c, n in ci.values() if c is not None]; sm = [c for c, n in cm.values() if c is not None]
        sh = [c for c, n in ch.values() if c is not None]
        si_d = [ci[F][0] for F in irg_f if ci[F][0] is not None and 'D' in irg_f[F]]
        si_e = [ci[F][0] for F in irg_f if ci[F][0] is not None and 'E' in irg_f[F]]
        out_g.append(dict(genus=genus, irg_fams=len(ci), irg_scored=len(si), matched_fams=len(cm), matched_scored=len(sm),
                          irg=float(np.mean(si)) if si else None, null=float(np.median(sm)) if len(sm) >= 3 else None,
                          irg_D=float(np.mean(si_d)) if si_d else None, irg_E=float(np.mean(si_e)) if si_e else None,
                          hk=float(np.mean(sh)) if sh else None))
        print(f"{genus}: IRG fams {len(ci)} scored {len(si)} | matched fams {len(cm)} scored {len(sm)} | HK {len(sh)}", flush=True)

    def test(key):
        gs = [g for g in out_g if g[key] is not None and g['null'] is not None]
        d = [g[key] - g['null'] for g in gs]
        if len(gs) < 10: return dict(n_genera=len(gs), verdict='too few genera')
        p = float(wilcoxon(d, alternative='less').pvalue) if any(d) else 1.0
        md = float(np.median(d))
        v = 'PASS' if p < 0.01 and md < 0 else 'opposite' if md > 0 else 'no clear difference'
        return dict(n_genera=len(gs), irg_median=round(float(np.median([g[key] for g in gs])), 3),
                    null_median=round(float(np.median([g['null'] for g in gs])), 3), median_diff=round(md, 3), p_one_sided=p, verdict=v)

    ro = dict(planned_2A=test('irg'), asp_type=test('irg_D'), glu_type=test('irg_E'),
              hk_reference=dict(n_genera=sum(g['hk'] is not None for g in out_g),
                                hk_median=round(float(np.median([g['hk'] for g in out_g if g['hk'] is not None])), 3) if any(g['hk'] is not None for g in out_g) else None),
              genera_total=len(out_g), genera_dropped_no_irg_score=sum(g['irg'] is None for g in out_g),
              genera_dropped_few_matched=sum(g['null'] is None for g in out_g))
    json.dump(ro, open(R / 'stage2a_readout.json', 'w'), indent=1)
    for name, rows in (('stage2a_genera.tsv', out_g), ('stage2a_families.tsv', fam_rows)):
        with open(R / name, 'w') as fh:
            w = csv.DictWriter(fh, list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
    print(json.dumps(ro, indent=1))


if __name__ == '__main__':
    main()
