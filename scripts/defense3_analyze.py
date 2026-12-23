"""A16 deep dive readout: T1/T1b (island-matched), T2 (rare GTPases), T3 (distance), T4 (robustness), T5 (guilt-by-association
scale), T6a-d (descriptive). Rules: docs/predictions_2026-12-23_defense_deep.md. Reuses Stage 1 data and matched genes.
Usage: python -I scripts/defense3_analyze.py --d data/defense2/chimera --d3 data/defense3"""
import argparse, csv, glob, gzip, json, os, random, re, sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

SEED = 20261223; NEIGH = 10
R = Path('results/defense3'); R.mkdir(parents=True, exist_ok=True)
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6,
          S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)


def read_fasta(p):
    seqs, k = {}, None
    for l in open(p):
        if l.startswith('>'): k = l[1:].split()[0]; seqs[k] = []
        elif k: seqs[k].append(l.strip())
    return {k: ''.join(v).rstrip('*') for k, v in seqs.items()}


def read_domtbl(p):
    """gene -> list of (pfam_name, acc, env_from, env_to, dom_score)"""
    out = defaultdict(list)
    for l in open(p):
        if l.startswith('#'): continue
        f = l.split()
        out[f[0]].append((f[3], f[4].split('.')[0], int(f[19]), int(f[20]), float(f[13])))
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--d', required=True); ap.add_argument('--d3', required=True)
    ap.add_argument('--perms', type=int, default=10000)
    a = ap.parse_args(); D = Path(a.d); D3 = Path(a.d3)
    log = open(R / 'stdout.txt', 'w')
    def say(*x):
        s = ' '.join(str(y) for y in x); print(s); log.write(s + '\n'); log.flush()

    gg = {r['assembly']: r['gtdb_genus'] for r in csv.DictReader(open('data/defense2/irg_genome_genus.tsv'), delimiter='\t')}
    nrep = Counter(r['gtdb_genus'] for r in csv.DictReader(open('data/defense2/genus_reps.tsv'), delimiter='\t'))
    genes = {}; by_contig = defaultdict(dict)
    for r in csv.DictReader(open(D / 'genes.tsv'), delimiter='\t'):
        r['idx'] = int(r['idx']); r['length'] = int(r['length']); genes[r['gene']] = r
        by_contig[(r['assembly'], r['contig'])][r['idx']] = r['gene']
    phylum = {gg[g['assembly']]: g['phylum'] for g in genes.values()}
    loci = list(csv.DictReader(open(D / 'irg_loci.tsv'), delimiter='\t'))
    s1 = {r['irg_name']: r for r in csv.DictReader(open('results/defense2/loci.tsv'), delimiter='\t')}
    irg_genes = {L['gene'] for L in loci}
    matched = defaultdict(list)
    for r in csv.DictReader(open('results/defense2/matched.tsv'), delimiter='\t'): matched[r['irg_name']].append(r['matched_gene'])
    partner = {r['member'] for r in csv.DictReader(open('results/defense2/partner_families.tsv'), delimiter='\t')
               if r['family_rep'] == 'GCF_900108945.1|NZ_FNYE01000023.1_72'}

    # defense marks, with tool, system type and system instance
    prim, df_g, pl_g = set(), set(), set(); stype = defaultdict(set); sinst = defaultdict(set)
    for asm in {g['assembly'] for g in genes.values()}:
        for f in glob.glob(str(D / 'df' / asm / '*defense_finder_genes.tsv')):
            for r in csv.DictReader(open(f), delimiter='\t'):
                gid = f"{asm}|{r['hit_id']}"; prim.add(gid); df_g.add(gid)
                stype[gid].add('DF:' + r['type']); sinst[gid].add(f"DF:{asm}:{r['sys_id']}")
        for f in glob.glob(str(D / 'padloc' / asm / '*_padloc.csv')):
            for r in csv.DictReader(open(f)):
                s = r['system']
                if s == 'DMS_other' or s.startswith('PDC-'): continue
                gid = f"{asm}|{r['target.name']}"; prim.add(gid); pl_g.add(gid)
                stype[gid].add('PL:' + s); sinst[gid].add(f"PL:{asm}:{r['system.number']}:{s}")
    no_rm = {g for g in prim if any('RM' not in t.split(':', 1)[1] for t in stype[g])}
    rm_names = sorted({t for g in prim for t in stype[g] if 'RM' in t.split(':', 1)[1]})
    no_rm1 = {g for g in prim if any(t.split(':', 1)[1].lower() != 'rm_type_i' for t in stype[g])}

    # per-genus families and prevalence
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
    def neigh_off(gid, lo, hi):
        g = genes[gid]; c = by_contig[(g['assembly'], g['contig'])]
        return [c[i] for d in range(lo, hi + 1) for i in (g['idx'] - d, g['idx'] + d) if i in c]
    def has_def(gid, marks=prim, k=NEIGH): return any(n in marks for n in neigh(gid, k))
    near_irg = set()
    for L in loci: near_irg.update(neigh(L['gene'])); near_irg.add(L['gene'])

    # new annotation
    mge_hits = read_domtbl(D3 / 'hmm_mge.domtbl'); gtp_hits = read_domtbl(D3 / 'hmm_gtp.domtbl')
    mge = set(mge_hits); gtp = set(gtp_hits)
    say(f'annotation: genes {len(genes)}, mobile-element marker genes {len(mge)}, GTPase-domain genes {len(gtp)}')
    def has_mge(gid): return any(n in mge for n in neigh(gid))
    def acc_share(gid):
        g = genes[gid]; gen = gg[g['assembly']]; ns = [n for n in neigh(gid) if n in fam and n not in prim]
        if not ns: return None
        return sum(nsp[n] < 0.5 * nrep[gen] for n in ns) / len(ns)

    def bar1(rows, key, mkey, perms=a.perms, seed=SEED):
        """rows: dicts with genus, focal value key (bool), matched values mkey (list of bool)"""
        rows = [r for r in rows if len(r[mkey]) >= 1]
        if not rows: return None
        gens = sorted({r['genus'] for r in rows}); gi = {g: i for i, g in enumerate(gens)}
        arrs = [np.array([r[key]] + r[mkey], dtype=float) for r in rows]; gidx = np.array([gi[r['genus']] for r in rows])
        tot = np.array([x.sum() for x in arrs]); ln = np.array([len(x) for x in arrs]); G = len(gens)
        cnt = np.bincount(gidx, None, G)
        def R_of(fv):
            ir = np.bincount(gidx, fv, G) / cnt
            nr = np.bincount(gidx, tot - fv, G) / np.bincount(gidx, ln - 1, G)
            return (ir.mean() / nr.mean()) if nr.mean() > 0 else float('inf'), ir.mean(), nr.mean()
        f0 = np.array([x[0] for x in arrs]); Robs, ir, nr = R_of(f0)
        rng = np.random.default_rng(seed); ge = 0
        # vectorised permutations: per locus, pick a random index; value = arr[idx]
        offs = np.concatenate([[0], np.cumsum(ln)[:-1]]); flat = np.concatenate(arrs)
        for _ in range(perms):
            j = (rng.random(len(arrs)) * ln).astype(int); fv = flat[offs + j]
            if R_of(fv)[0] >= Robs - 1e-12: ge += 1
        p = (1 + ge) / (perms + 1)
        return dict(n_loci=len(rows), n_genera=G, irg_rate=round(float(ir), 4), null_rate=round(float(nr), 4),
                    R=round(float(Robs), 3), p=round(p, 5), n_matched=int((ln - 1).sum()))
    def verdict1(b, explained='EXPLAINED'):
        if b is None: return 'NOT COMPUTABLE'
        return 'PASS' if b['R'] >= 2 and b['p'] < 0.01 else explained if b['R'] <= 1.5 else 'INCONCLUSIVE'

    # Stage 1 rows (primary genera, >=3 matched)
    base = []
    for L in loci:
        r1 = s1[L['irg_name']]; m = matched[L['irg_name']]
        if int(r1['n_reps_genus']) < 5 or len(m) < 3: continue
        base.append(dict(irg_name=L['irg_name'], gene=L['gene'], genus=r1['genus'], phylum=r1['phylum'], type=r1['type'],
                         avail=int(r1['avail']), m=m))
    out = {}
    chk = bar1([dict(genus=r['genus'], f=has_def(r['gene']), mv=[has_def(x) for x in r['m']]) for r in base], 'f', 'mv', perms=2000)
    say('Stage 1 Bar 1 re-derived (check, 2,000 perms):', chk)
    out['stage1_check'] = chk

    # ---------------- T1 / T1b ----------------
    def t1(extra_mge):
        rows, drop = [], Counter()
        by_asm = defaultdict(list)
        for gid, g in genes.items(): by_asm[g['assembly']].append(gid)
        for L in loci:
            r1 = s1[L['irg_name']]
            if int(r1['n_reps_genus']) < 5: continue
            gid = L['gene']; asm = L['assembly']; genus = gg[asm]
            if gid not in fam: drop['IRG not clustered'] += 1; continue
            A0 = acc_share(gid); M0 = has_mge(gid)
            if A0 is None: drop['IRG has no scorable neighbours'] += 1; continue
            n0, len0, av0 = nsp[gid], genes[gid]['length'], len(neigh(gid)); tol = max(1, 0.5 * n0)
            cands = []
            for x in sorted(by_asm[asm]):
                if x in near_irg or x in prim or x not in fam or fam[x] in irg_fams[genus]: continue
                if abs(nsp[x] - n0) > tol or abs(genes[x]['length'] - len0) > 0.3 * len0 or abs(len(neigh(x)) - av0) > 2: continue
                Ax = acc_share(x)
                if Ax is None or abs(Ax - A0) > 0.10 + 1e-9: continue
                if extra_mge and has_mge(x) != M0: continue
                cands.append(x)
            if len(cands) < 3: drop['fewer than 3 candidates'] += 1; continue
            rng = random.Random(f'{SEED}:{L["irg_name"]}:{"T1b" if extra_mge else "T1"}')
            m = rng.sample(cands, min(20, len(cands)))
            rows.append(dict(genus=genus, f=has_def(gid), mv=[has_def(x) for x in m], A=A0, Am=float(np.mean([acc_share(x) for x in m]))))
        return rows, drop
    for name, flag in (('T1', False), ('T1b', True)):
        rows, drop = t1(flag)
        b = bar1(rows, 'f', 'mv'); v = verdict1(b)
        if b: b.update(mean_A_irg=round(float(np.mean([r['A'] for r in rows])), 3), mean_A_matched=round(float(np.mean([r['Am'] for r in rows])), 3))
        out[name] = dict(result=b, verdict=v, dropped=dict(drop))
        say(f'{name}:', b, '->', v, '| dropped', dict(drop))
    # accessory share context: Stage 1 matched genes vs IRGs
    a_irg = [acc_share(r['gene']) for r in base]; a_m = [acc_share(x) for r in base for x in r['m']]
    out['accessory_share_stage1'] = dict(irg_mean=round(float(np.mean([x for x in a_irg if x is not None])), 3),
                                         matched_mean=round(float(np.mean([x for x in a_m if x is not None])), 3))
    say('accessory share (Stage 1 sets): IRG', out['accessory_share_stage1'])
    out['mge_near'] = dict(irg=round(float(np.mean([has_mge(r['gene']) for r in base])), 3),
                           matched=round(float(np.mean([has_mge(x) for r in base for x in r['m']])), 3))
    say('mobile-element marker within 10 genes (Stage 1 sets):', out['mge_near'])

    # ---------------- T2 ----------------
    loci_by_genus = defaultdict(list)
    for L in loci:
        r1 = s1[L['irg_name']]
        if int(r1['n_reps_genus']) >= 5 and L['gene'] in fam: loci_by_genus[gg[L['assembly']]].append(L['gene'])
    asm_by_genus = defaultdict(set)
    for L in loci: asm_by_genus[gg[L['assembly']]].add(L['assembly'])
    comp = defaultdict(list)
    for gid in gtp:
        if gid not in genes or gid not in fam: continue
        asm = genes[gid]['assembly']; genus = gg[asm]
        if genus not in loci_by_genus: continue
        if gid in irg_genes or fam[gid] in irg_fams[genus] or gid in partner or gid in prim: continue
        nmax = max(nsp[x] for x in loci_by_genus[genus])
        if nsp[gid] <= max(1, 1.5 * nmax): comp[genus].append(gid)
    gens = sorted(g for g in loci_by_genus if comp[g])
    def rgtp(labels_by_genus):
        ir = np.mean([np.mean(v[0]) for v in labels_by_genus]); cr = np.mean([np.mean(v[1]) for v in labels_by_genus])
        return ir / cr if cr > 0 else float('inf'), ir, cr
    data = [([has_def(x) for x in loci_by_genus[g]], [has_def(x) for x in comp[g]]) for g in gens]
    Robs, ir, cr = rgtp(data)
    rng = np.random.default_rng(SEED); ge = 0
    pooled = [np.array(i + c, dtype=float) for i, c in data]; ni = [len(i) for i, c in data]
    for _ in range(a.perms):
        perm = []
        for v, k in zip(pooled, ni):
            s = rng.permutation(v); perm.append((s[:k], s[k:]))
        if rgtp(perm)[0] >= Robs - 1e-12: ge += 1
    p = (1 + ge) / (a.perms + 1)
    v = 'IRG-SPECIFIC' if Robs >= 1.5 and p < 0.05 else 'SHARED WITH RARE GTPASES' if Robs <= 1.2 else 'INCONCLUSIVE'
    ncomp = sum(len(comp[g]) for g in gens); near = sum(x in near_irg for g in gens for x in comp[g])
    dyn = [(g, x) for g in gens for x in comp[g] if any(h[0] == 'Dynamin_N' for h in gtp_hits[x])]
    dyn_rate = float(np.mean([has_def(x) for g, x in dyn])) if dyn else None
    comp_names = Counter(max(gtp_hits[x], key=lambda h: h[4])[0] for g in gens for x in comp[g])
    out['T2'] = dict(n_genera=len(gens), n_irg_loci=sum(ni), n_comparators=ncomp, comparators_within_10_of_irg=near,
                     irg_rate=round(float(ir), 4), comparator_rate=round(float(cr), 4), R_gtp=round(float(Robs), 3), p=round(p, 5),
                     verdict=v, stage1_matched_rate=chk['null_rate'],
                     dynamin_like=dict(n=len(dyn), genera=len({g for g, x in dyn}), rate=None if dyn_rate is None else round(dyn_rate, 4)),
                     comparator_top_domains=comp_names.most_common(12))
    say('T2:', out['T2'])

    # ---------------- T3 ----------------
    t3 = {}
    for lo, hi in ((1, 3), (4, 6), (7, 10)):
        def hb(x): return any(n in prim for n in neigh_off(x, lo, hi))
        gi = defaultdict(lambda: [[], []])
        for r in base:
            gi[r['genus']][0].append(hb(r['gene'])); gi[r['genus']][1].extend(hb(x) for x in r['m'])
        irr = np.mean([np.mean(v[0]) for v in gi.values()]); mr = np.mean([np.mean(v[1]) for v in gi.values()])
        t3[f'{lo}-{hi}'] = dict(irg=round(float(irr), 4), matched=round(float(mr), 4), ratio=round(float(irr / mr), 3) if mr > 0 else None)
    r13, r710 = t3['1-3']['ratio'], t3['7-10']['ratio']
    t3['reading'] = 'tight' if (r13 is not None and r710 is not None and r13 >= 2 * r710) else 'island-level'
    out['T3'] = t3; say('T3:', t3)

    # ---------------- T4 ----------------
    t4 = {}
    variants = {'a_DF_only': dict(marks=df_g), 'b_PADLOC_only': dict(marks=pl_g), 'c_no_RM': dict(marks=no_rm),
                'd_no_RM_type_I': dict(marks=no_rm1), 'e_full_neighbourhood': dict(sub=lambda r: r['avail'] == 20),
                'g_pm5': dict(k=5)}
    for name, vv in variants.items():
        marks = vv.get('marks', prim); k = vv.get('k', NEIGH); sub = vv.get('sub', lambda r: True)
        rows = [dict(genus=r['genus'], f=has_def(r['gene'], marks, k), mv=[has_def(x, marks, k) for x in r['m']]) for r in base if sub(r)]
        t4[name] = bar1(rows, 'f', 'mv'); say('T4', name, t4[name])
    lopo = {}
    for ph in sorted({r['phylum'] for r in base}):
        rows = [dict(genus=r['genus'], f=has_def(r['gene']), mv=[has_def(x) for x in r['m']]) for r in base if r['phylum'] != ph]
        lopo[ph] = bar1(rows, 'f', 'mv', perms=1000)
    mn = min(lopo, key=lambda k: lopo[k]['R'])
    t4['f_leave_one_phylum_out'] = dict(lowest=mn, lowest_R=lopo[mn]['R'], lowest_p=lopo[mn]['p'], all={k: v['R'] for k, v in lopo.items()})
    say('T4 f LOPO:', t4['f_leave_one_phylum_out'])
    Rs = [v['R'] for k, v in t4.items() if k != 'f_leave_one_phylum_out'] + [lopo[mn]['R']]
    fr = [k for k, v in t4.items() if k != 'f_leave_one_phylum_out' and v['R'] <= 1.5] + ([f'f (drop {mn})'] if lopo[mn]['R'] <= 1.5 else [])
    t4['verdict'] = 'ROBUST' if min(Rs) >= 2 else ('FRAGILE: ' + ', '.join(fr)) if fr else 'MOSTLY ROBUST'
    t4['rm_names_in_c'] = rm_names
    out['T4'] = t4; say('T4 verdict:', t4['verdict'])

    # ---------------- T5 ----------------
    gfam = {}; gmem = defaultdict(list)
    for l in gzip.open(D3 / 'global_cluster.tsv.gz', 'rt'):
        rep, m = l.rstrip('\n').split('\t')
        if m in genes: gfam[m] = rep; gmem[rep].append(m)
    def member_hit(m, Fset):
        own = sinst.get(m, set())
        for n in neigh(m):
            if n in Fset or n not in prim: continue
            if own and (sinst[n] & own): continue
            return True
        return False
    def D_of(members):
        Fset = set(members); bg = defaultdict(list)
        for m in members: bg[gg[genes[m]['assembly']]].append(member_hit(m, Fset))
        return float(np.mean([np.mean(v) for v in bg.values()])), len(bg)
    irg_gf = {gfam[g] for g in irg_genes if g in gfam}
    D_irg, ng_irg = D_of(sorted(irg_genes))
    fams = []
    for rep, ms in gmem.items():
        ngen = len({gg[genes[m]['assembly']] for m in ms})
        if ngen < 10 or rep in irg_gf: continue
        dfrac = sum(m in prim for m in ms) / len(ms)
        pv = [nsp[m] / nrep[gg[genes[m]['assembly']]] for m in ms if m in nsp and nrep[gg[genes[m]['assembly']]] >= 5]
        Dv, _ = D_of(ms)
        fams.append(dict(rep=rep, n=len(ms), genera=ngen, def_frac=round(dfrac, 3), med_prev=round(float(np.median(pv)), 3) if pv else None, D=round(Dv, 4)))
    acc = [f for f in fams if f['def_frac'] < 0.05 and f['med_prev'] is not None and f['med_prev'] <= 0.5]
    alln = [f for f in fams if f['def_frac'] < 0.05]; deff = [f for f in fams if f['def_frac'] >= 0.5]
    pct = lambda S: round(100 * float(np.mean([f['D'] < D_irg for f in S])), 2) if S else None
    q = lambda S, x: round(float(np.percentile([f['D'] for f in S], x)), 4) if S else None
    v5 = 'TOP-TIER' if D_irg > q(acc, 99) else 'NOTABLE' if D_irg > q(acc, 95) else 'ORDINARY'
    rank_acc = 1 + sum(f['D'] > D_irg for f in acc)
    top = sorted(alln, key=lambda f: -f['D'])[:20]
    out['T5'] = dict(D_irg=round(D_irg, 4), irg_genera=ng_irg, n_families_10genera=len(fams), n_accessory_nondefense=len(acc),
                     n_all_nondefense=len(alln), n_defense_families=len(deff), irg_percentile_accessory=pct(acc), irg_rank_accessory=rank_acc,
                     irg_percentile_all_nondefense=pct(alln), acc_q95=q(acc, 95), acc_q99=q(acc, 99), acc_median=q(acc, 50),
                     defense_family_median_D=q(deff, 50), verdict=v5, top20_nondefense=top)
    say('T5:', {k: v for k, v in out['T5'].items() if k != 'top20_nondefense'})
    with open(R / 'T5_families.tsv', 'w') as fh:
        fh.write('rep\tn\tgenera\tdef_frac\tmed_prev\tD\n')
        for f in sorted(fams, key=lambda f: -f['D']): fh.write('\t'.join(str(f[k]) for k in ('rep', 'n', 'genera', 'def_frac', 'med_prev', 'D')) + '\n')
    with open(R / 'T5_top20.faa', 'w') as fh:
        allp = {}
        for f in top:
            asm = f['rep'].split('|')[0]
            if asm not in allp: allp[asm] = read_fasta(D / 'prot' / f'{asm}.faa')
            fh.write(f">{f['rep']}\n{allp[asm][f['rep'].split('|', 1)[1]]}\n")

    # ---------------- T6a-d ----------------
    full = read_domtbl(D3 / 'hmm_full_small.domtbl')
    seq = {}
    for asm in {genes[g]['assembly'] for g in irg_genes | partner}:
        p = read_fasta(D / 'prot' / f'{asm}.faa'); seq.update({f'{asm}|{k}': v for k, v in p.items()})
    def ploop(s):
        m = re.search(r'G.{4}GK[ST]', s[:200])
        if m: return 'GK' + m.group(0)[-1]
        m = re.search(r'G.{4}G[A-Z][ST]', s[:200])
        return ('G' + m.group(0)[-2:]) if m else 'none'
    t6 = {}
    t6['a_ploop'] = dict(irg=Counter(ploop(seq[g]) for g in irg_genes).most_common(),
                         partner=Counter(ploop(seq[g]) for g in partner).most_common())
    def arch(g): return '+'.join(h[0] for h in sorted(full.get(g, []), key=lambda h: h[2])) or '(none)'
    t6['b_architecture'] = dict(irg=Counter(arch(g) for g in irg_genes).most_common(10), partner=Counter(arch(g) for g in partner).most_common(10))
    # T6c recurrent neighbour families (global families) within +-5
    near_i, near_m = defaultdict(set), defaultdict(int); nm_total = 0
    for r in base:
        for n in neigh(r['gene'], 5):
            if n in gfam and n not in irg_genes: near_i[gfam[n]].add(r['genus'])
        for x in r['m']:
            nm_total += 1
            for n in set(gfam[n] for n in neigh(x, 5) if n in gfam): near_m[n] += 1
    loci_with = defaultdict(int)
    for r in base:
        for fr_ in {gfam[n] for n in neigh(r['gene'], 5) if n in gfam and n not in irg_genes}: loci_with[fr_] += 1
    rec = []
    for fr_, gs in near_i.items():
        if len(gs) < 5: continue
        ms = gmem[fr_]
        names = Counter(arch(m) for m in ms if m in full).most_common(1)
        rec.append(dict(rep=fr_, genera_near_irg=len(gs), irg_loci_share=round(loci_with[fr_] / len(base), 4),
                        matched_share=round(near_m[fr_] / nm_total, 4), def_frac=round(sum(m in prim for m in ms) / len(ms), 3),
                        types=Counter(t for m in ms for t in stype.get(m, ())).most_common(2), pfam=names[0][0] if names else '(not annotated)',
                        is_partner=any(m in partner for m in ms)))
    t6['c_recurrent_neighbours'] = sorted(rec, key=lambda d: -d['genera_near_irg'])
    # T6d hydrophobic segment after IIGP match
    def hseg(g):
        s = seq[g]; ends = [h[3] for h in gtp_hits.get(g, []) if h[0] == 'IIGP']
        if not ends: return None
        st = max(ends)
        for i in range(st, len(s) - 18):
            w = s[i:i + 19]
            if np.mean([KD.get(c, 0) for c in w]) >= 1.6: return True
        return False
    hi = [(hseg(L['gene']), s1[L['irg_name']]['irg_def'] == 'True') for L in loci]
    hi = [(h, d) for h, d in hi if h is not None]
    from scipy.stats import fisher_exact
    tab = [[sum(h and d for h, d in hi), sum((not h) and d for h, d in hi)], [sum(h and not d for h, d in hi), sum((not h) and not d for h, d in hi)]]
    hp = [hseg(g) for g in partner]
    t6['d_hydrophobic_proxy'] = dict(irg_with_def=f'{tab[0][0]}/{tab[0][0] + tab[0][1]}', irg_without_def=f'{tab[1][0]}/{tab[1][0] + tab[1][1]}',
                                     fisher_p=round(float(fisher_exact(tab)[1]), 4), partner=f'{sum(1 for x in hp if x)}/{sum(1 for x in hp if x is not None)} (of {len(hp)}; rest lack an IIGP match)')
    out['T6'] = t6
    say('T6a:', t6['a_ploop']); say('T6b:', t6['b_architecture']); say('T6d:', t6['d_hydrophobic_proxy'])
    say('T6c (top 15):'); [say('  ', d) for d in t6['c_recurrent_neighbours'][:15]]

    # Part 4 prevalence
    json.dump(out, open(R / 'readout.json', 'w'), indent=1, default=str)
    say('== done')


if __name__ == '__main__':
    main()
