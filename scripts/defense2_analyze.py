#!/usr/bin/env python
"""A14 Stage 1 readout (docs/predictions_2026-12-23_defense_stage1.md): IRG loci vs matched rare genes.
Inputs: the Chimera outputs copied to --d (genes.tsv, irg_loci.tsv, prot/, df/, padloc/, clu/).
Writes results/defense2/{readout.json, loci.tsv, matched.tsv, stdout}."""
import argparse, csv, glob, gzip, json, os, random, subprocess, sys, tempfile
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))

NEIGH, PARTNER, SEED = 10, 3, 20261223
R = Path('results/defense2'); R.mkdir(parents=True, exist_ok=True)


def read_fasta(p):
    out, n = {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; out[n] = []
        elif n: out[n].append(l.strip())
    return {k: ''.join(v) for k, v in out.items()}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--d', required=True); ap.add_argument('--perms', type=int, default=10000)
    ap.add_argument('--draws', type=int, default=1000)
    a = ap.parse_args(); D = Path(a.d)
    gg = {r['assembly']: r['gtdb_genus'] for r in csv.DictReader(open('data/defense2/irg_genome_genus.tsv'), delimiter='\t')}
    nrep = Counter(r['gtdb_genus'] for r in csv.DictReader(open('data/defense2/genus_reps.tsv'), delimiter='\t'))
    genes = {}; by_contig = defaultdict(dict)
    for r in csv.DictReader(open(D / 'genes.tsv'), delimiter='\t'):
        r['idx'] = int(r['idx']); r['length'] = int(r['length']); genes[r['gene']] = r
        by_contig[(r['assembly'], r['contig'])][r['idx']] = r['gene']
    phylum = {}
    for g in genes.values(): phylum[gg[g['assembly']]] = g['phylum']
    loci = list(csv.DictReader(open(D / 'irg_loci.tsv'), delimiter='\t'))
    irg_gene = {L['gene'] for L in loci}

    # defense marks
    prim, sec, systype = set(), set(), defaultdict(set)
    for asm in {g['assembly'] for g in genes.values()}:
        for f in glob.glob(str(D / 'df' / asm / '*defense_finder_genes.tsv')):
            for r in csv.DictReader(open(f), delimiter='\t'):
                gid = f"{asm}|{r['hit_id']}"; t = r.get('type') or r.get('model_fqn', '').split('/')[-2]
                prim.add(gid); sec.add(gid); systype[gid].add('DF:' + t)
        for f in glob.glob(str(D / 'padloc' / asm / '*_padloc.csv')):
            for r in csv.DictReader(open(f)):
                gid = f"{asm}|{r['target.name']}"; s = r['system']
                if s == 'DMS_other': continue
                sec.add(gid)
                if not s.startswith('PDC-'): prim.add(gid); systype[gid].add('PL:' + s)
    df_done = sum(os.path.exists(D / 'df' / a_ / 'done') for a_ in {g['assembly'] for g in genes.values()})
    pl_done = sum(os.path.exists(D / 'padloc' / a_ / 'done') for a_ in {g['assembly'] for g in genes.values()})

    # families and prevalence (species count) per genus
    fam, nsp = {}, {}
    for f in glob.glob(str(D / 'clu' / '*_cluster.tsv.gz')):
        members = defaultdict(list)
        for l in gzip.open(f, 'rt'):
            rep, m = l.rstrip('\n').split('\t'); members[rep].append(m)
        for rep, ms in members.items():
            sp = len({m.split('|')[0] for m in ms})
            for m in ms:
                if m in genes: fam[m] = rep; nsp[m] = sp
    irg_fams = defaultdict(set)
    for L in loci:
        if L['gene'] in fam: irg_fams[gg[L['assembly']]].add(fam[L['gene']])

    def neigh(gid, k=NEIGH):
        g = genes[gid]; c = by_contig[(g['assembly'], g['contig'])]
        return [c[i] for i in range(g['idx'] - k, g['idx'] + k + 1) if i != g['idx'] and i in c]

    def has_def(gid, marks=prim): return any(n in marks for n in neigh(gid))

    near_irg = set()
    for L in loci:
        near_irg.update(neigh(L['gene'])); near_irg.add(L['gene'])

    # matched genes
    by_asm = defaultdict(list)
    for gid, g in genes.items(): by_asm[g['assembly']].append(gid)
    rows, drop = [], Counter()
    for L in loci:
        gid = L['gene']; asm = L['assembly']; genus = gg[asm]
        if gid not in fam: drop['IRG not clustered'] += 1; continue
        n0, len0, av0 = nsp[gid], genes[gid]['length'], len(neigh(gid))
        tol = max(1, 0.5 * n0)
        cands = sorted(x for x in by_asm[asm] if x not in near_irg and x not in prim and x in fam
                       and fam[x] not in irg_fams[genus] and abs(nsp[x] - n0) <= tol
                       and abs(genes[x]['length'] - len0) <= 0.3 * len0 and abs(len(neigh(x)) - av0) <= 2)
        rng = random.Random(f'{SEED}:{L["irg_name"]}')
        m = rng.sample(cands, min(20, len(cands)))
        rows.append(dict(irg_name=L['irg_name'], gene=gid, assembly=asm, genus=genus, phylum=phylum[genus], n_reps_genus=nrep[genus],
                         irg_species=n0, irg_len=len0, avail=av0, n_cands=len(cands), matched=m,
                         irg_def=has_def(gid), irg_def_sec=has_def(gid, sec), irg_is_defense=gid in prim,
                         m_def=[has_def(x) for x in m], m_def_sec=[has_def(x, sec) for x in m]))
    with open(R / 'matched.tsv', 'w') as fh:
        fh.write('irg_name\tirg_gene\tgenus\tmatched_gene\n')
        for r in rows:
            for x in r['matched']: fh.write(f"{r['irg_name']}\t{r['gene']}\t{r['genus']}\t{x}\n")
    prim_rows = [r for r in rows if r['n_reps_genus'] >= 5 and len(r['matched']) >= 3]
    for r in rows:
        if r['n_reps_genus'] < 5: drop['genus < 5 species reps'] += 1
        elif len(r['matched']) < 3: drop['fewer than 3 matched genes'] += 1

    def bar1(sub, key='irg_def', mkey='m_def', perms=a.perms, seed=SEED):
        if not sub: return None
        gens = sorted({r['genus'] for r in sub}); gi = {g: i for i, g in enumerate(gens)}
        arrs = [np.array([r[key]] + r[mkey], dtype=float) for r in sub]; gidx = np.array([gi[r['genus']] for r in sub])
        def R_of(focal_vals, null_sum, null_n):
            ir = np.bincount(gidx, focal_vals, len(gens)) / np.bincount(gidx, None, len(gens))
            nr = np.bincount(gidx, null_sum, len(gens)) / np.bincount(gidx, null_n, len(gens))
            return (ir.mean() / nr.mean()) if nr.mean() > 0 else float('inf'), ir.mean(), nr.mean()
        tot = np.array([x.sum() for x in arrs]); ln = np.array([len(x) for x in arrs])
        f0 = np.array([x[0] for x in arrs])
        Robs, ir, nr = R_of(f0, tot - f0, ln - 1)
        rng = np.random.default_rng(seed); ge = 0
        for _ in range(perms):
            j = [rng.integers(len(x)) for x in arrs]; fv = np.array([x[k] for x, k in zip(arrs, j)])
            if R_of(fv, tot - fv, ln - 1)[0] >= Robs: ge += 1
        p = (1 + ge) / (perms + 1)
        verdict = 'PASS' if Robs >= 2 and p < 0.01 else 'STOP' if Robs <= 1.5 else 'INCONCLUSIVE'
        return dict(n_loci=len(sub), n_genera=len(gens), irg_rate=round(float(ir), 4), null_rate=round(float(nr), 4),
                    R=round(float(Robs), 3), p=p, verdict=verdict, n_matched=int((ln - 1).sum()))

    out = dict(tool_runs=dict(genomes=len({g['assembly'] for g in genes.values()}), df_done=df_done, padloc_done=pl_done,
                              genera_clustered=len(glob.glob(str(D / 'clu' / '*_cluster.tsv.gz'))), irg_loci=len(loci)),
               dropped=dict(drop), irgs_called_defense=sum(r['irg_is_defense'] for r in rows))
    out['bar1'] = bar1(prim_rows)
    # bar 2: all genera, all IRG loci
    dg = sorted({gg[L['assembly']] for L in loci if has_def(L['gene'])})
    ph = sorted({phylum[g] for g in dg})
    out['bar2'] = dict(genera=len(dg), phyla=len(ph), phyla_list=ph, verdict='PASS' if len(dg) >= 10 and len(ph) >= 3 else 'FAIL')

    # bar 3a: system types within 10 genes
    def types_near(gid):
        return set().union(*[systype.get(n, set()) for n in neigh(gid)]) if neigh(gid) else set()
    def max_genera(focals_by_genus, fn):
        cnt = defaultdict(set)
        for genus, gid in focals_by_genus:
            for t in fn(gid): cnt[t].add(genus)
        if not cnt: return 0, None
        t = max(cnt, key=lambda k: (len(cnt[k]), k)); return len(cnt[t]), t
    obs3a = max_genera([(r['genus'], r['gene']) for r in prim_rows], types_near)
    rng = random.Random(SEED); null3a = []
    draws = [[(r['genus'], rng.choice(r['matched'])) for r in prim_rows] for _ in range(a.draws)]
    for d in draws: null3a.append(max_genera(d, types_near)[0])
    q95 = float(np.percentile(null3a, 95))
    out['bar3a'] = dict(M=obs3a[0], type=obs3a[1], null_q95=q95, null_median=float(np.median(null3a)),
                        verdict='PASS' if obs3a[0] >= 5 and obs3a[0] > q95 else 'FAIL',
                        top_types=Counter(t for r in prim_rows for t in types_near(r['gene'])).most_common(10))

    # bar 3b: partner families within 3 genes
    focal_all = {r['gene'] for r in prim_rows} | {x for r in prim_rows for x in r['matched']}
    part = {}
    for f in focal_all:
        part[f] = [n for n in neigh(f, PARTNER) if n not in focal_all and not (n in fam and fam[n] in irg_fams[gg[genes[n]['assembly']]])]
    need = sorted({n for v in part.values() for n in v})
    seqs = {}
    for asm in {genes[n]['assembly'] for n in need}:
        s = read_fasta(D / 'prot' / f'{asm}.faa')
        for n in need:
            if genes[n]['assembly'] == asm: seqs[n] = s[n.split('|', 1)[1]]
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / 'p.faa'
        with open(fa, 'w') as fh:
            for i, n in enumerate(need): fh.write(f'>{i}\n{seqs[n]}\n')
        subprocess.run(['mmseqs', 'easy-cluster', str(fa), f'{td}/c', f'{td}/tmp', '--min-seq-id', '0.3', '-c', '0.8',
                        '--cov-mode', '0', '-v', '1'], check=True)
        pf = {}
        for l in open(f'{td}/c_cluster.tsv'):
            rep, m = l.split(); pf[need[int(m)]] = need[int(rep)]
    fam_near = lambda gid: {pf[n] for n in part[gid]}
    obs3b = max_genera([(r['genus'], r['gene']) for r in prim_rows], fam_near)
    null3b = [max_genera(d, fam_near)[0] for d in draws]
    q95b = float(np.percentile(null3b, 95))
    def fam_name(rep):
        g = genes[rep]; return f"{rep} ({g['length']} aa){' [defense]' if rep in prim else ''}"
    out['bar3b'] = dict(M=obs3b[0], family_rep=fam_name(obs3b[1]) if obs3b[1] else None, null_q95=q95b,
                        null_median=float(np.median(null3b)), verdict='PASS' if obs3b[0] >= 5 and obs3b[0] > q95b else 'FAIL',
                        n_partner_proteins=len(need))
    # descriptive: top partner families (members, offset from the IRG, strand) for characterisation
    cnt = defaultdict(set)
    for r in prim_rows:
        for f_ in fam_near(r['gene']): cnt[f_].add(r['genus'])
    top = sorted(cnt, key=lambda k: -len(cnt[k]))[:5]
    with open(R / 'partner_families.tsv', 'w') as fh, open(R / 'partner_families.faa', 'w') as fa:
        fh.write('family_rep\tn_genera\tmember\tgenus\tirg_gene\toffset\tsame_strand\tlength\tis_defense\n')
        for f_ in top:
            for r in prim_rows:
                for n in part[r['gene']]:
                    if pf[n] == f_:
                        off = genes[n]['idx'] - genes[r['gene']]['idx']
                        fh.write(f"{f_}\t{len(cnt[f_])}\t{n}\t{r['genus']}\t{r['gene']}\t{off}\t{genes[n]['strand'] == genes[r['gene']]['strand']}\t{genes[n]['length']}\t{n in prim}\n")
                        fa.write(f">{n} fam={f_}\n{seqs[n]}\n")
    out['bar3b']['top_families_genera'] = [len(cnt[f_]) for f_ in top]
    b3 = 'PASS' if 'PASS' in (out['bar3a']['verdict'], out['bar3b']['verdict']) else 'FAIL'
    b1 = out['bar1']['verdict']
    out['stage1_verdict'] = ('behaves like a defense gene (pending Stage 2)' if b1 == 'PASS' and out['bar2']['verdict'] == 'PASS' and b3 == 'PASS'
                             else 'STOP: enrichment explained by rarity' if b1 == 'STOP' else
                             f'bar1 {b1}, bar2 {out["bar2"]["verdict"]}, bar3 {b3}')

    # reported with it
    from build_panel import irg_keys  # noqa
    ki = irg_keys('data/align/full_irg.aln'); prot = read_fasta('data/windows_full/prot.fa')
    pid = {L['irg_name']: L['protein_id'] for L in loci}
    def itype(name):
        k = [i for i, (lab, _) in ki.get(pid[name], {}).items() if lab == 'res106']
        return prot[name][k[0]] if k else '?'
    for r in rows: r['type'] = itype(r['irg_name'])
    out['reported'] = dict(
        secondary_definition=bar1(prim_rows, 'irg_def_sec', 'm_def_sec'),
        glu_type=bar1([r for r in prim_rows if r['type'] == 'E'], perms=2000),
        asp_type=bar1([r for r in prim_rows if r['type'] == 'D'], perms=2000),
        small_genera=bar1([r for r in rows if r['n_reps_genus'] < 5 and len(r['matched']) >= 3], perms=2000))
    json.dump(out, open(R / 'readout.json', 'w'), indent=1, default=str)
    with open(R / 'loci.tsv', 'w') as fh:
        keys = ['irg_name', 'gene', 'assembly', 'genus', 'phylum', 'type', 'n_reps_genus', 'irg_species', 'irg_len', 'avail', 'n_cands',
                'irg_def', 'irg_def_sec', 'irg_is_defense']
        w = csv.DictWriter(fh, keys + ['n_matched', 'matched_def_rate'], delimiter='\t', extrasaction='ignore'); w.writeheader()
        for r in rows: w.writerow({**r, 'n_matched': len(r['matched']), 'matched_def_rate': round(float(np.mean(r['m_def'])), 3) if r['m_def'] else ''})
    print(json.dumps(out, indent=1, default=str))


if __name__ == '__main__':
    main()
