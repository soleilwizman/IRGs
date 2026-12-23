#!/usr/bin/env python
"""A15 Stage 2B (descriptive): strains within 13 species. Per species: prevalence of the IRG, its Stage 1 matched
genes and the housekeeping GTPase (orthologs >= 70% identity, >= 80% coverage of both), and neighbourhood
conservation among carriers (families: MMseqs2 70%/80% over the species' proteomes). Writes results/defense2/stage2b_*."""
import argparse, csv, json, subprocess, tempfile
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import numpy as np
import pyrodigal

R = Path('results/defense2'); K = 10


def read_fasta(p):
    out, name, buf = {}, None, []
    for line in open(p):
        if line.startswith('>'):
            if name: out[name] = ''.join(buf)
            name = line[1:].split()[0]; buf = []
        else: buf.append(line.strip().upper())
    if name: out[name] = ''.join(buf)
    return out


def call(fna, asm):
    contigs = read_fasta(fna); gf = pyrodigal.GeneFinder(meta=False)
    gf.train(*[s.encode() for s in contigs.values() if len(s) >= 1000], translation_table=11)
    prot = {}
    for c, s in contigs.items():
        for i, gn in enumerate(sorted(gf.find_genes(s.encode()), key=lambda g: g.begin)):
            prot[f'{asm}|{c}_{i + 1}'] = gn.translate(translation_table=11).rstrip('*')
    return prot


def split_id(m):
    g, pid = m.split('|', 1); c, n = pid.rsplit('_', 1); return g, c, int(n)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--dl', required=True); ap.add_argument('--d', required=True); a = ap.parse_args()
    D = Path(a.d); rows = list(csv.DictReader(open('data/defense2/stage2b_genomes.tsv'), delimiter='\t'))
    loci = list(csv.DictReader(open(R / 'loci.tsv'), delimiter='\t'))
    matched = defaultdict(list)
    for r in csv.DictReader(open(R / 'matched.tsv'), delimiter='\t'): matched[r['irg_gene']].append(r['matched_gene'])
    # housekeeping gene per reference genome (2a HK locus mapped to Stage 1 calls)
    s1 = {(r['assembly'], r['contig'], int(r['start1'])): r['gene'] for r in csv.DictReader(open(D / 'genes.tsv'), delimiter='\t')}
    win = {r['locus']: r for r in csv.DictReader(open('results/exp2a/loci.tsv'), delimiter='\t') if r['kind'] == 'HK'}
    hk = {}
    for r in csv.DictReader(open('results/exp2a/genes_in_windows.tsv'), delimiter='\t'):
        L = win.get(r['locus'])
        if L and r['gene'] == L['focal_gene']:
            g = s1.get((L['assembly'], L['contig'], int(r['start1']) + int(L['win_start0'])))
            if g: hk[L['assembly']] = g
    by_sp = defaultdict(list)
    for r in rows: by_sp[(r['species'], r['reference_assembly'])].append(r['assembly'])
    res = []
    for (sp, ref), accs in sorted(by_sp.items()):
        prot = {}; missing = 0
        for acc in accs:
            fn = list((Path(a.dl) / acc).glob('*_genomic.fna'))
            if len(fn) != 1: missing += 1; continue
            prot.update(call(fn[0], acc))
        refp = {f'{ref}|{k}': v for k, v in read_fasta(D / 'prot' / f'{ref}.faa').items()}
        irgs = [L['gene'] for L in loci if L['assembly'] == ref]
        q = {'IRG': irgs, 'MATCHED': [x for g in irgs for x in matched[g]], 'HK': [hk[ref]] if ref in hk else []}
        allp = {**prot, **refp}
        with tempfile.TemporaryDirectory() as td:
            with open(f'{td}/q.faa', 'w') as fh:
                for kind, gs in q.items():
                    for g in gs: fh.write(f'>{g}\n{refp[g]}\n')
            with open(f'{td}/t.faa', 'w') as fh:
                for k, v in prot.items(): fh.write(f'>{k}\n{v}\n')
            with open(f'{td}/all.faa', 'w') as fh:
                for k, v in allp.items(): fh.write(f'>{k}\n{v}\n')
            subprocess.run(['mmseqs', 'easy-search', f'{td}/q.faa', f'{td}/t.faa', f'{td}/hits.m8', f'{td}/tmp', '-v', '1',
                            '--format-output', 'query,target,fident,qcov,tcov,bits'], check=True)
            subprocess.run(['mmseqs', 'easy-cluster', f'{td}/all.faa', f'{td}/c', f'{td}/tmp2', '--min-seq-id', '0.7', '-c', '0.8',
                            '--cov-mode', '0', '-v', '1'], check=True)
            best = {}
            for l in open(f'{td}/hits.m8'):
                qq, t, fi, qc, tc, b = l.split('\t')
                if float(fi) >= 0.7 and float(qc) >= 0.8 and float(tc) >= 0.8:
                    k = (qq, t.split('|')[0])
                    if k not in best or float(b) > best[k][1]: best[k] = (t, float(b))
            fam = {}
            for l in open(f'{td}/c_cluster.tsv'):
                rep, m = l.split(); fam[m] = rep
        pos = defaultdict(dict)
        for m in allp:
            g, c, n = split_id(m); pos[(g, c)][n] = m
        n_gen = len({k.split('|')[0] for k in prot})

        def conserv(gene):
            copies = [gene] + [best[(gene, g)][0] for g in {k.split('|')[0] for k in prot} if (gene, g) in best]
            F = fam[gene]; sets = []
            for m in copies:
                g, c, n = split_id(m); p = pos[(g, c)]
                nb = [p[n + k] for k in range(-K, K + 1) if k and (n + k) in p]
                if len(nb) >= 10: sets.append({fam[x] for x in nb if fam[x] != F})
            if len(sets) < 3: return None
            return float(np.mean([len(x & y) / len(x | y) if (x | y) else 0.0 for x, y in combinations(sets, 2)]))

        prev = lambda gene: sum((gene, g) in best for g in {k.split('|')[0] for k in prot}) / n_gen
        r = dict(species=sp, reference=ref, genomes=n_gen, missing=missing,
                 irg_prev=float(np.mean([prev(g) for g in q['IRG']])),
                 matched_prev_median=float(np.median([prev(g) for g in q['MATCHED']])) if q['MATCHED'] else None,
                 hk_prev=prev(q['HK'][0]) if q['HK'] else None)
        ci = [conserv(g) for g in q['IRG']]; ci = [x for x in ci if x is not None]
        cm = [conserv(g) for g in q['MATCHED']]; cm = [x for x in cm if x is not None]
        ch = conserv(q['HK'][0]) if q['HK'] else None
        r.update(irg_cons=float(np.mean(ci)) if ci else None, matched_cons_median=float(np.median(cm)) if cm else None, hk_cons=ch,
                 n_matched=len(q['MATCHED']))
        res.append(r); print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    summ = dict(species=len(res),
                irg_patchier_than_matched=sum(1 for r in res if r['matched_prev_median'] is not None and r['irg_prev'] < r['matched_prev_median']),
                irg_less_conserved_than_matched=sum(1 for r in res if r['irg_cons'] is not None and r['matched_cons_median'] is not None and r['irg_cons'] < r['matched_cons_median']),
                comparable_conservation=sum(1 for r in res if r['irg_cons'] is not None and r['matched_cons_median'] is not None),
                median_irg_prev=float(np.median([r['irg_prev'] for r in res])),
                median_matched_prev=float(np.median([r['matched_prev_median'] for r in res if r['matched_prev_median'] is not None])),
                median_hk_prev=float(np.median([r['hk_prev'] for r in res if r['hk_prev'] is not None])))
    json.dump(dict(per_species=res, summary=summ), open(R / 'stage2b_readout.json', 'w'), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == '__main__':
    main()
