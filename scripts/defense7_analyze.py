#!/usr/bin/env python
"""A19 R1 readout (docs/predictions_2026-12-23_function.md): powered replication of the defense link on new genomes.
Stage 1 rules unchanged (matched rare genes from the same genome, Bar 1 R, within-locus permutations).
Inputs: Chimera outputs copied to --d (genes.tsv, irg_loci.tsv, df/, padloc/, clu/); --types (IRG gene -> D/E/?).
Writes results/defense7/{r1_readout.json, r1_loci.tsv}."""
import argparse, csv, glob, gzip, json, os, random
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

NEIGH, SEED = 10, 20261223
R = Path('results/defense7'); R.mkdir(parents=True, exist_ok=True)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--d', required=True); ap.add_argument('--perms', type=int, default=10000)
    ap.add_argument('--types', default='data/defense7/irg_types.tsv')
    a = ap.parse_args(); D = Path(a.d)
    gg = {r['assembly']: r['gtdb_genus'] for r in csv.DictReader(open('data/defense7/irg_genome_genus.tsv'), delimiter='\t')}
    reps = {}
    for f in ('data/defense2/genus_reps.tsv', 'data/defense5/genus_reps.tsv'):
        for r in csv.DictReader(open(f), delimiter='\t'): reps[r['genome']] = r['gtdb_genus']
    nrep = Counter(reps.values())
    genes = {}; by_contig = defaultdict(dict)
    for r in csv.DictReader(open(D / 'genes.tsv'), delimiter='\t'):
        r['idx'] = int(r['idx']); r['length'] = int(r['length']); genes[r['gene']] = r
        by_contig[(r['assembly'], r['contig'])][r['idx']] = r['gene']
    loci = list(csv.DictReader(open(D / 'irg_loci.tsv'), delimiter='\t'))
    asms = {g['assembly'] for g in genes.values()}

    prim, sec, systype = set(), set(), defaultdict(set)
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

    # families (prevalence = genomes in the family); IRG families of a genus include Stage 1 / held-out IRGs of that genus
    fam, nsp, famgen = {}, {}, {}
    for f in glob.glob(str(D / 'clu' / '*_cluster.tsv.gz')):
        genus = Path(f).name.replace('_cluster.tsv.gz', ''); members = defaultdict(list)
        for l in gzip.open(f, 'rt'):
            rep, m = l.rstrip('\n').split('\t'); members[rep].append(m)
        for rep, ms in members.items():
            sp = len({m.split('|')[0] for m in ms})
            for m in ms:
                famgen[m] = (genus, rep)
                if m in genes: fam[m] = rep; nsp[m] = sp
    old_irg = [r['gene'] for f in ('data/defense2/chimera/irg_loci.tsv', 'data/defense5/chimera/irg_loci.tsv') if os.path.exists(f)
               for r in csv.DictReader(open(f), delimiter='\t')]
    irg_fams = defaultdict(set)
    for gname in [L['gene'] for L in loci] + old_irg:
        if gname in famgen: irg_fams[famgen[gname][0]].add(famgen[gname][1])

    def neigh(gid, k=NEIGH):
        g = genes[gid]; c = by_contig[(g['assembly'], g['contig'])]
        return [c[i] for i in range(g['idx'] - k, g['idx'] + k + 1) if i != g['idx'] and i in c]
    def has_def(gid, marks=prim): return any(n in marks for n in neigh(gid))
    near_irg = set()
    for L in loci: near_irg.update(neigh(L['gene'])); near_irg.add(L['gene'])
    by_asm = defaultdict(list)
    for gid, g in genes.items(): by_asm[g['assembly']].append(gid)
    types = {r['gene']: r['type'] for r in csv.DictReader(open(a.types), delimiter='\t')} if os.path.exists(a.types) else {}

    rows, drop = [], Counter()
    for L in loci:
        gid = L['gene']; asm = L['assembly']; genus = gg[asm]
        if gid not in fam: drop['IRG not clustered'] += 1; continue
        n0, len0, av0 = nsp[gid], genes[gid]['length'], len(neigh(gid)); tol = max(1, 0.5 * n0)
        cands = sorted(x for x in by_asm[asm] if x not in near_irg and x not in prim and x in fam
                       and fam[x] not in irg_fams[genus] and abs(nsp[x] - n0) <= tol
                       and abs(genes[x]['length'] - len0) <= 0.3 * len0 and abs(len(neigh(x)) - av0) <= 2)
        m = random.Random(f'{SEED}:{L["irg_name"]}').sample(cands, min(20, len(cands)))
        rows.append(dict(irg_name=L['irg_name'], gene=gid, assembly=asm, species=L.get('species', ''), genus=genus, phylum=L['phylum'],
                         n_reps_genus=nrep[genus], irg_species=n0, irg_len=len0, avail=av0, n_cands=len(cands), matched=m,
                         irg_def=has_def(gid), irg_def_sec=has_def(gid, sec), irg_is_defense=gid in prim, type=types.get(gid, '?'),
                         m_def=[has_def(x) for x in m], m_def_sec=[has_def(x, sec) for x in m],
                         def_types=sorted(set().union(*[systype.get(n, set()) for n in neigh(gid)])) if neigh(gid) else []))
    prim_rows = [r for r in rows if r['n_reps_genus'] >= 5 and len(r['matched']) >= 3]
    for r in rows:
        if r['n_reps_genus'] < 5: drop['genus < 5 species reps'] += 1
        elif len(r['matched']) < 3: drop['fewer than 3 matched genes'] += 1

    def bar1(sub, key='irg_def', mkey='m_def', perms=a.perms):
        if not sub: return None
        gens = sorted({r['genus'] for r in sub}); gi = {g: i for i, g in enumerate(gens)}; G = len(gens)
        gidx = np.array([gi[r['genus']] for r in sub]); ng = np.bincount(gidx, minlength=G)
        f0 = np.array([float(r[key]) for r in sub]); L = np.array([len(r[mkey]) + 1 for r in sub])
        pad = np.zeros((len(sub), L.max())); pad[:, 0] = f0
        for i, r in enumerate(sub): pad[i, 1:L[i]] = r[mkey]
        tot = pad.sum(1)
        def R_of(fv):
            ir = np.bincount(gidx, fv, G) / ng; nr = np.bincount(gidx, tot - fv, G) / np.bincount(gidx, L - 1, G)
            return (ir.mean() / nr.mean()) if nr.mean() > 0 else float('inf'), ir.mean(), nr.mean()
        Robs, ir, nr = R_of(f0); rng = np.random.default_rng(SEED); ge = 0
        for _ in range(perms):
            j = np.floor(rng.random(len(sub)) * L).astype(int)
            if R_of(pad[np.arange(len(sub)), j])[0] >= Robs: ge += 1
        p = (1 + ge) / (perms + 1)
        verdict = 'Replicates' if Robs >= 2 and p < 0.01 else 'Fails' if Robs <= 1.5 else 'Inconclusive'
        return dict(n_loci=len(sub), n_genera=G, irg_loci_with_defense=int(f0.sum()), irg_rate=round(float(ir), 4),
                    null_rate=round(float(nr), 4), R=round(float(Robs), 3), p=p, verdict=verdict, n_matched=int((L - 1).sum()))

    out = dict(tool_runs=dict(genomes=len(asms), df_done=df_done, padloc_done=pl_done, irg_loci=len(loci),
                              genera_clustered=len(glob.glob(str(D / 'clu' / '*_cluster.tsv.gz')))),
               dropped=dict(drop), irgs_called_defense=sum(r['irg_is_defense'] for r in rows),
               power=json.load(open('data/defense7/power.json')) if os.path.exists('data/defense7/power.json') else None)
    out['primary'] = bar1(prim_rows)
    gens = sorted({r['genus'] for r in prim_rows}); loo = []
    for g in gens:
        b = bar1([r for r in prim_rows if r['genus'] != g], perms=0)
        if b: loo.append((b['R'], g))
    out['reported'] = dict(
        all_loci=bar1([r for r in rows if len(r['matched']) >= 3]),
        asp_type=bar1([r for r in prim_rows if r['type'] == 'D'], perms=2000),
        glu_type=bar1([r for r in prim_rows if r['type'] == 'E'], perms=2000),
        secondary_definition=bar1(prim_rows, 'irg_def_sec', 'm_def_sec', perms=2000),
        leave_one_genus_out_min=dict(R=min(loo)[0], genus=min(loo)[1]) if loo else None,
        per_genus={g: dict(species=len({r['species'] for r in prim_rows if r['genus'] == g}),
                           loci=sum(r['genus'] == g for r in prim_rows),
                           with_defense=sum(r['irg_def'] for r in prim_rows if r['genus'] == g)) for g in gens},
        types_near_irgs=Counter(t for r in prim_rows for t in r['def_types']).most_common(15),
        median_neighbours=float(np.median([r['avail'] for r in prim_rows])) if prim_rows else None)
    json.dump(out, open(R / 'r1_readout.json', 'w'), indent=1, default=str)
    with open(R / 'r1_loci.tsv', 'w') as fh:
        keys = ['irg_name', 'gene', 'assembly', 'species', 'genus', 'phylum', 'type', 'n_reps_genus', 'irg_species', 'irg_len', 'avail',
                'n_cands', 'irg_def', 'irg_def_sec', 'irg_is_defense']
        w = csv.DictWriter(fh, keys + ['n_matched', 'matched_def_rate', 'def_types'], delimiter='\t', extrasaction='ignore'); w.writeheader()
        for r in rows:
            w.writerow({**r, 'n_matched': len(r['matched']), 'def_types': ','.join(r['def_types']),
                        'matched_def_rate': round(float(np.mean(r['m_def'])), 3) if r['m_def'] else ''})
    print(json.dumps({k: v for k, v in out.items() if k != 'power'}, indent=1, default=str))


if __name__ == '__main__':
    main()
