"""A18 H readout: Stage 1 matched-gene test on the 29 held-out IRGs.
Usage: python -I scripts/defense5_analyze.py --d data/defense5/chimera"""
import argparse, csv, glob, gzip, json, os, random
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
SEED = 20261223; NEIGH = 10; R = Path('results/defense5'); R.mkdir(parents=True, exist_ok=True)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--d', required=True); ap.add_argument('--perms', type=int, default=10000)
    a = ap.parse_args(); D = Path(a.d)
    gg = {r['assembly']: r['gtdb_genus'] for r in csv.DictReader(open('data/defense5/irg_genome_genus.tsv'), delimiter='\t')}
    nrep = Counter(r['gtdb_genus'] for r in csv.DictReader(open('data/defense5/genus_reps.tsv'), delimiter='\t'))
    genes = {}; by_contig = defaultdict(dict)
    for r in csv.DictReader(open(D / 'genes.tsv'), delimiter='\t'):
        r['idx'] = int(r['idx']); r['length'] = int(r['length']); genes[r['gene']] = r
        by_contig[(r['assembly'], r['contig'])][r['idx']] = r['gene']
    phylum = {gg[g['assembly']]: g['phylum'] for g in genes.values()}
    loci = list(csv.DictReader(open(D / 'irg_loci.tsv'), delimiter='\t'))
    prim, sec, systype = set(), set(), defaultdict(set)
    asms = {g['assembly'] for g in genes.values()}
    for asm in asms:
        for f in glob.glob(str(D / 'df' / asm / '*defense_finder_genes.tsv')):
            for r in csv.DictReader(open(f), delimiter='\t'):
                gid = f"{asm}|{r['hit_id']}"; prim.add(gid); sec.add(gid); systype[gid].add('DF:' + r['type'])
        for f in glob.glob(str(D / 'padloc' / asm / '*_padloc.csv')):
            for r in csv.DictReader(open(f)):
                gid = f"{asm}|{r['target.name']}"; s = r['system']
                if s == 'DMS_other': continue
                sec.add(gid)
                if not s.startswith('PDC-'): prim.add(gid); systype[gid].add('PL:' + s)
    df_done = sum(os.path.exists(D / 'df' / x / 'done') for x in asms); pl_done = sum(os.path.exists(D / 'padloc' / x / 'done') for x in asms)
    # families: prevalence = species count; IRG families = families holding a held-out or a Stage 1 IRG of the genus
    s1_irg = {r['gene'] for r in csv.DictReader(open('data/defense2/chimera/irg_loci.tsv'), delimiter='\t')}
    fam, nsp, irg_fams = {}, {}, defaultdict(set)
    held_irg = {L['gene'] for L in loci}
    for f in glob.glob(str(D / 'clu' / '*_cluster.tsv.gz')):
        genus = Path(f).name.replace('_cluster.tsv.gz', ''); members = defaultdict(list)
        for l in gzip.open(f, 'rt'):
            rep, m = l.rstrip('\n').split('\t'); members[rep].append(m)
        for rep, ms in members.items():
            sp = len({m.split('|')[0] for m in ms})
            if any(m in held_irg or m in s1_irg for m in ms): irg_fams[genus].add(rep)
            for m in ms:
                if m in genes: fam[m] = rep; nsp[m] = sp

    def neigh(gid, k=NEIGH):
        g = genes[gid]; c = by_contig[(g['assembly'], g['contig'])]
        return [c[i] for i in range(g['idx'] - k, g['idx'] + k + 1) if i != g['idx'] and i in c]
    def has_def(gid, marks=prim): return any(n in marks for n in neigh(gid))
    near_irg = set()
    for L in loci: near_irg.update(neigh(L['gene'])); near_irg.add(L['gene'])
    by_asm = defaultdict(list)
    for gid, g in genes.items(): by_asm[g['assembly']].append(gid)
    rows, drop = [], Counter()
    for L in loci:
        gid = L['gene']; asm = L['assembly']; genus = gg[asm]
        if gid not in fam: drop['IRG not clustered'] += 1; continue
        n0, len0, av0 = nsp[gid], genes[gid]['length'], len(neigh(gid)); tol = max(1, 0.5 * n0)
        cands = sorted(x for x in by_asm[asm] if x not in near_irg and x not in prim and x in fam and fam[x] not in irg_fams[genus]
                       and abs(nsp[x] - n0) <= tol and abs(genes[x]['length'] - len0) <= 0.3 * len0 and abs(len(neigh(x)) - av0) <= 2)
        m = random.Random(f'{SEED}:{L["irg_name"]}').sample(cands, min(20, len(cands)))
        rows.append(dict(irg_name=L['irg_name'], gene=gid, assembly=asm, genus=genus, phylum=phylum[genus], n_reps_genus=nrep[genus],
                         irg_species=n0, irg_len=len0, avail=av0, n_cands=len(cands), matched=m, irg_def=has_def(gid),
                         irg_def_types=sorted({t for n in neigh(gid) if n in prim for t in systype[n]}),
                         m_def=[has_def(x) for x in m]))
    prim_rows = [r for r in rows if len(r['matched']) >= 3]
    for r in rows:
        if len(r['matched']) < 3: drop['fewer than 3 matched genes'] += 1

    def bar1(sub, perms=a.perms):
        if not sub: return None
        gens = sorted({r['genus'] for r in sub}); gi = {g: i for i, g in enumerate(gens)}
        arrs = [np.array([r['irg_def']] + r['m_def'], dtype=float) for r in sub]; gidx = np.array([gi[r['genus']] for r in sub])
        def R_of(fv, ns, nn):
            ir = np.bincount(gidx, fv, len(gens)) / np.bincount(gidx, None, len(gens))
            nr = np.bincount(gidx, ns, len(gens)) / np.bincount(gidx, nn, len(gens))
            return (ir.mean() / nr.mean()) if nr.mean() > 0 else float('inf'), ir.mean(), nr.mean()
        tot = np.array([x.sum() for x in arrs]); ln = np.array([len(x) for x in arrs]); f0 = np.array([x[0] for x in arrs])
        Robs, ir, nr = R_of(f0, tot - f0, ln - 1); rng = np.random.default_rng(SEED); ge = 0
        for _ in range(perms):
            j = [rng.integers(len(x)) for x in arrs]; fv = np.array([x[k] for x, k in zip(arrs, j)])
            if R_of(fv, tot - fv, ln - 1)[0] >= Robs: ge += 1
        p = (1 + ge) / (perms + 1)
        v = 'REPLICATES' if Robs >= 2 and p < 0.05 else ('CONSISTENT' if Robs > 1 else 'DOES NOT REPLICATE')
        return dict(n_loci=len(sub), n_genera=len(gens), irg_rate=round(float(ir), 4), null_rate=round(float(nr), 4), R=round(float(Robs), 3),
                    p=p, verdict=v, n_matched=int((ln - 1).sum()), loci_with_defense=int(f0.sum()))
    out = dict(tool_runs=dict(genomes=len(asms), df_done=df_done, padloc_done=pl_done, genera_clustered=len(glob.glob(str(D / 'clu' / '*_cluster.tsv.gz'))),
                              irg_loci=len(loci)), dropped=dict(drop), all_loci_with_defense=sum(r['irg_def'] for r in rows), n_rows=len(rows))
    out['primary'] = bar1(prim_rows)
    out['genera_ge5'] = bar1([r for r in prim_rows if r['n_reps_genus'] >= 5])
    out['median_neighbours_available'] = float(np.median([r['avail'] for r in rows])) if rows else None
    out['defense_types_near_irgs'] = dict(Counter(t for r in rows for t in r['irg_def_types']))
    json.dump(out, open(R / 'readout.json', 'w'), indent=1, default=str)
    with open(R / 'loci.tsv', 'w') as fh:
        fh.write('irg_name\tgenus\tphylum\tn_reps_genus\tavail\tn_matched\tirg_def\tm_def_rate\tdefense_types\n')
        for r in rows:
            fh.write(f"{r['irg_name']}\t{r['genus']}\t{r['phylum']}\t{r['n_reps_genus']}\t{r['avail']}\t{len(r['matched'])}\t{r['irg_def']}\t"
                     f"{(sum(r['m_def']) / len(r['m_def'])) if r['m_def'] else ''}\t{','.join(r['irg_def_types'])}\n")
    print(json.dumps(out, indent=1, default=str))


if __name__ == '__main__':
    main()
