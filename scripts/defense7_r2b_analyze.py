#!/usr/bin/env python
"""A19 R2b readout: do bacteria with IRGs keep more CRISPR spacers against jumbo phages (>= 200 kb)?
Inputs in --d (copied from Chimera irg/defense7/r2b): hits.tsv, phage_len.tsv, spacers.fa, minced/*.done list (done.txt),
data_report.jsonl (phage hosts). Genome pool: data/defense7/r2b_genomes.tsv. Writes results/defense7/r2b_readout.json."""
import argparse, csv, json, math
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

SEED, JUMBO = 20261223, 200000
R = Path('results/defense7'); R.mkdir(parents=True, exist_ok=True)


def mh(tables):
    """tables: list of (a, b, c, d) with a = IRG & event, b = IRG & no event, c = non-IRG & event, d = non-IRG & no event."""
    num = den = 0.0; s_a = s_e = s_v = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n < 2: continue
        num += a * d / n; den += b * c / n
        r1, r2, c1, c2 = a + b, c + d, a + c, b + d
        s_a += a; s_e += r1 * c1 / n; s_v += r1 * r2 * c1 * c2 / (n * n * (n - 1)) if n > 1 else 0
    OR = num / den if den > 0 else float('inf')
    chi = (abs(s_a - s_e) - 0.5) ** 2 / s_v if s_v > 0 else float('nan')
    p = math.erfc(math.sqrt(chi / 2)) if chi == chi else float('nan')
    return dict(OR_MH=round(OR, 3), cmh_chi2=round(chi, 3) if chi == chi else None, p_two_sided=p)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--d', required=True); ap.add_argument('--perms', type=int, default=10000)
    a = ap.parse_args(); D = Path(a.d)
    pool = list(csv.DictReader(open('data/defense7/r2b_genomes.tsv'), delimiter='\t'))
    irg = {r['assembly']: int(r['irg']) for r in pool}; genus = {r['assembly']: r['genus'] for r in pool}
    done = {l.strip() for l in open(D / 'done.txt') if l.strip()}
    plen = {}
    for l in open(D / 'phage_len.tsv'):
        n, L = l.split(); plen[n] = int(L); plen[n.split('.')[0]] = int(L)
    host = {}
    if (D / 'data_report.jsonl').exists():
        for l in open(D / 'data_report.jsonl'):
            j = json.loads(l); acc = j.get('accession', ''); h = j.get('host', {}) or {}
            host[acc] = h.get('organismName') or h.get('lineage', [{}])[-1].get('name', '') if isinstance(h, dict) else ''
    spacers = defaultdict(set)
    for l in open(D / 'spacers.fa'):
        if l.startswith('>'): g, s = l[1:].strip().split('|'); spacers[g].add(s)
    match = defaultdict(set)  # (genome, spacer) -> phage accessions
    for l in open(D / 'hits.tsv'):
        f = l.rstrip('\n').split('\t')
        q, sid, pid, qs, qe, qlen = f[0], f[1], float(f[2]), int(f[6]), int(f[7]), int(f[12])
        if pid >= 95 and (abs(qe - qs) + 1) / qlen >= 0.95: match[q].add(sid.split('|')[-1] if '|' in sid else sid)
    def is_jumbo(p): return plen.get(p, plen.get(p.split('.')[0], 0)) >= JUMBO
    per = {}
    for g in pool:
        asm = g['assembly']; sp = spacers.get(asm, set())
        ph = [s for s in sp if match.get(f'{asm}|{s}')]; ju = [s for s in ph if any(is_jumbo(p) for p in match[f'{asm}|{s}'])]
        nj = [s for s in ph if any(not is_jumbo(p) for p in match[f'{asm}|{s}'])]
        per[asm] = dict(irg=irg[asm], genus=genus[asm], minced=asm in done, n_spacers=len(sp), n_phage=len(ph), n_jumbo=len(ju), n_nonjumbo=len(nj))
    inf = [x for x in per if per[x]['n_phage'] > 0]

    def D_stat(lab, key):
        by = defaultdict(lambda: ([], []))
        for x in inf:
            v = per[x][key] / per[x]['n_phage']; by[per[x]['genus']][lab[x]].append(v)
        diffs = [np.mean(v[1]) - np.mean(v[0]) for v in by.values() if v[0] and v[1]]
        return (float(np.mean(diffs)) if diffs else float('nan')), len(diffs)
    def test(key):
        lab = {x: per[x]['irg'] for x in inf}; Dobs, ng = D_stat(lab, key)
        if ng == 0: return dict(D=None, genera=0, p=None)
        byg = defaultdict(list)
        for x in inf: byg[per[x]['genus']].append(x)
        rng = np.random.default_rng(SEED); ge = 0
        for _ in range(a.perms):
            pl = {}
            for g, xs in byg.items():
                ls = [lab[x] for x in xs]; rng.shuffle(ls); pl.update(zip(xs, ls))
            if D_stat(pl, key)[0] >= Dobs: ge += 1
        return dict(D=round(Dobs, 4), genera=ng, p=(1 + ge) / (a.perms + 1))
    n_inf_irg = sum(per[x]['irg'] for x in inf)
    prim = test('n_jumbo')
    verdict = ('Underpowered' if n_inf_irg < 15 else 'Supports a jumbo-phage link' if prim['D'] is not None and prim['D'] > 0 and prim['p'] < 0.05
               else 'No signal')
    def share(k, cond):
        xs = [x for x in per if per[x]['irg'] == k]; return dict(n=len(xs), share=round(sum(cond(per[x]) for x in xs) / max(1, len(xs)), 4))
    tabs = defaultdict(lambda: [0, 0, 0, 0])
    for x, v in per.items():
        ev = v['n_jumbo'] > 0; i = (0 if ev else 1) if v['irg'] else (2 if ev else 3); tabs[v['genus']][i] += 1
    tabs_arr = defaultdict(lambda: [0, 0, 0, 0])
    for x, v in per.items():
        ev = v['n_spacers'] > 0; i = (0 if ev else 1) if v['irg'] else (2 if ev else 3); tabs_arr[v['genus']][i] += 1
    jhost = Counter()
    for x in per:
        for s in spacers.get(x, ()):
            for p in match.get(f'{x}|{s}', ()):
                if is_jumbo(p): jhost[(host.get(p, host.get(p.split('.')[0], '?')) or '?', per[x]['genus'], per[x]['irg'])] += 1
    out = dict(pool=len(pool), irg_genomes=sum(irg.values()), genera=len({genus[x] for x in per}), minced_done=len(done & set(irg)),
               spacers_total=sum(v['n_spacers'] for v in per.values()), phages=len({k for k in plen if '.' in k}),
               jumbo_phages=sum(1 for k, v in plen.items() if '.' in k and v >= JUMBO),
               informative=dict(irg=n_inf_irg, non_irg=len(inf) - n_inf_irg),
               primary=dict(**prim, verdict=verdict),
               reported=dict(any_array=dict(irg=share(1, lambda v: v['n_spacers'] > 0), non_irg=share(0, lambda v: v['n_spacers'] > 0),
                                            cmh=mh(list(tabs_arr.values()))),
                             any_jumbo_spacer=dict(irg=share(1, lambda v: v['n_jumbo'] > 0), non_irg=share(0, lambda v: v['n_jumbo'] > 0),
                                                   cmh=mh(list(tabs.values()))),
                             nonjumbo_control=test('n_nonjumbo'),
                             jumbo_hosts=[dict(host=h, genus=g, irg=i, spacer_hits=n) for (h, g, i), n in jhost.most_common(30)]))
    json.dump(out, open(R / 'r2b_readout.json', 'w'), indent=1)
    with open(R / 'r2b_genomes.tsv', 'w') as fh:
        w = csv.writer(fh, delimiter='\t'); w.writerow(['assembly', 'genus', 'irg', 'n_spacers', 'n_phage', 'n_jumbo', 'n_nonjumbo'])
        for x, v in sorted(per.items()): w.writerow([x, v['genus'], v['irg'], v['n_spacers'], v['n_phage'], v['n_jumbo'], v['n_nonjumbo']])
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
