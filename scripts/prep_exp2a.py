#!/usr/bin/env python
"""Experiment 2a windows (amendment A9a).

Per genome holding a scored IRG: pyrodigal gene calls on the whole assembly (single mode, table 11);
loci = each scored IRG, one housekeeping GTPase (Era > Der > EngB from the A1 set), three random genes
(seed 20261221 + accession; >= 20 kb from any A1 IRG and the housekeeping locus; contig >= min(shortest
IRG contig, 40 kb)), and (exploratory) scored YchF-excluded controls. Window = focal gene +- 20 kb, cut
at contig ends. Writes windows.fna (all windows), per-window faa + gff, loci.tsv and genes_in_windows.tsv.
"""
import argparse, csv, random
from collections import defaultdict
from pathlib import Path
import pyrodigal

SEED, FLANK, NEIGH = 20261221, 20000, 10


def read_fasta(p):
    out, name, buf = {}, None, []
    for line in open(p):
        if line.startswith('>'):
            if name: out[name] = ''.join(buf)
            name = line[1:].split()[0]; buf = []
        else:
            buf.append(line.strip().upper())
    if name: out[name] = ''.join(buf)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genes', required=True, help='data/windows_full/genes.tsv')
    ap.add_argument('--sets', required=True, help='data/full_sets (irg.tsv, housekeeping.tsv)')
    ap.add_argument('--ctrl-ids', required=True)
    ap.add_argument('--genomes', required=True, help='dir of NCBI assemblies (one folder per accession)')
    ap.add_argument('--out', required=True)
    ap.add_argument('--limit', type=int, default=0, help='test: first N genomes only')
    a = ap.parse_args(); out = Path(a.out); (out / 'win').mkdir(parents=True, exist_ok=True)
    genes = list(csv.DictReader(open(a.genes), delimiter='\t'))
    ctrl_keep = {l.strip() for l in open(a.ctrl_ids) if l.strip()}
    a1_irg = defaultdict(list)
    for r in csv.DictReader(open(Path(a.sets) / 'irg.tsv'), delimiter='\t'):
        a1_irg[r['genome'][3:]].append(r)
    a1_hk = defaultdict(list)
    for r in csv.DictReader(open(Path(a.sets) / 'housekeeping.tsv'), delimiter='\t'):
        a1_hk[r['genome'][3:]].append(r)
    by_asm = defaultdict(list)
    for g in genes:
        by_asm[g['assembly']].append(g)
    asms = sorted(asm for asm, gs in by_asm.items() if any(g['role'] == 'IRG' for g in gs))
    if a.limit: asms = asms[:a.limit]
    loci_f = open(out / 'loci.tsv', 'w'); gw_f = open(out / 'genes_in_windows.tsv', 'w'); fna_f = open(out / 'windows.fna', 'w')
    loci_f.write('locus\tassembly\tgenus\tphylum\tkind\tfocal_name\tcontig\tcontig_len\twin_start0\twin_end\tfocal_gene\tneighbors\tnote\n')
    gw_f.write('locus\tgene\tidx\tstart1\tend\tstrand\n')
    stats = defaultdict(int)
    for asm in asms:
        fn = [p for p in (Path(a.genomes) / asm).glob('GC[AF]_*_genomic.fna')]
        if len(fn) != 1:
            stats['no_genome'] += 1; continue
        contigs = read_fasta(fn[0])
        gf = pyrodigal.GeneFinder(meta=False)
        gf.train(*[s.encode() for s in contigs.values() if len(s) >= 1000], translation_table=11)
        called = {}
        for c, s in contigs.items():
            called[c] = sorted(([gn.begin, gn.end, gn.strand, gn.translate(translation_table=11).rstrip('*')] for gn in gf.find_genes(s.encode())),
                               key=lambda x: x[0])

        def find(contig, start1, end1, strand):
            for i, (b, e, st, _) in enumerate(called.get(contig, [])):
                if st == strand and ((strand == 1 and e == end1) or (strand == -1 and b == start1)):
                    return i
            return None

        gs = by_asm[asm]; genus, phylum = gs[0]['genus'], gs[0]['phylum']
        loci = []
        for g in gs:
            if g['role'] == 'IRG' or (g['role'] == 'CTRL' and g['protein_id'] in ctrl_keep):
                st = 1 if g['strand'] == '+' else -1
                i = find(g['contig'], int(g['start0']) + 1, int(g['end']), st)
                kind = 'IRG' if g['role'] == 'IRG' else 'CTRL'
                if i is None:
                    stats[f'unmatched_{kind}'] += 1; continue
                loci.append((kind, g['name'], g['contig'], i))
        irg_contig_len = min((len(contigs[g['contig']]) for g in gs if g['role'] == 'IRG'), default=0)
        hk = None
        for role in ('Era', 'Der', 'EngB'):
            rows = [r for r in a1_hk.get(asm, []) if r['role'] == role]
            if rows:
                r = rows[0]; st = 1 if r['strand'] == '+' else -1
                i = find(r['contig'], int(r['start']), int(r['end']), st)
                if i is not None:
                    hk = (role, r['prot'], r['contig'], i); break
        if hk:
            loci.append(('HK', f'{asm}|{hk[1].split("|")[-1]}|{hk[0]}', hk[2], hk[3]))
        else:
            stats['no_hk'] += 1
        # random loci
        avoid = defaultdict(list)
        for r in a1_irg.get(asm, []):
            avoid[r['contig']].append((int(r['start']), int(r['end'])))
        if hk:
            b, e = called[hk[2]][hk[3]][:2]; avoid[hk[2]].append((b, e))
        min_len = min(irg_contig_len, 40000)
        pool = []
        for c, lst in called.items():
            if len(contigs[c]) < min_len: continue
            for i, (b, e, st, _) in enumerate(lst):
                if all(e < x0 - 20000 or b > x1 + 20000 for x0, x1 in avoid.get(c, [])):
                    pool.append((c, i))
        rng = random.Random(f'{SEED}:{asm}')
        for j, (c, i) in enumerate(rng.sample(pool, min(3, len(pool)))):
            loci.append(('RANDOM', f'{asm}|random{j}', c, i))
        if len(pool) < 3: stats['short_random_pool'] += 1
        # windows
        for kind, name, c, i in loci:
            lst = called[c]; L = len(contigs[c])
            b, e = lst[i][:2]
            w0, w1 = max(0, b - 1 - FLANK), min(L, e + FLANK)
            inwin = [k for k, (bb, ee, _, _) in enumerate(lst) if bb - 1 >= w0 and ee <= w1]
            pos = inwin.index(i)
            neigh = inwin[max(0, pos - NEIGH):pos] + inwin[pos + 1:pos + 1 + NEIGH]
            lid = f'L{stats["loci"]:05d}'; stats['loci'] += 1
            seq = contigs[c][w0:w1]
            fna_f.write(f'>{lid}\n{seq}\n')
            (out / 'win' / f'{lid}.fna').write_text(f'>{lid}\n{seq}\n')
            faa, gff = [], ['##gff-version 3']
            for n_, k in enumerate(inwin, 1):
                bb, ee, st, prot = lst[k]
                gid = f'{lid}_{n_}'
                faa.append(f'>{gid} # {bb - w0} # {ee - w0} # {st} # ID={gid}\n{prot}\n')
                gff.append(f'{lid}\tpyrodigal\tCDS\t{bb - w0}\t{ee - w0}\t.\t{"+" if st == 1 else "-"}\t0\tID={gid};')
                gw_f.write(f'{lid}\t{gid}\t{k}\t{bb - w0}\t{ee - w0}\t{st}\n')
            (out / 'win' / f'{lid}.faa').write_text(''.join(faa))
            (out / 'win' / f'{lid}.gff').write_text('\n'.join(gff) + '\n')
            focal = f'{lid}_{pos + 1}'
            nb = ','.join(f'{lid}_{inwin.index(k) + 1}' for k in neigh)
            loci_f.write(f'{lid}\t{asm}\t{genus}\t{phylum}\t{kind}\t{name}\t{c}\t{L}\t{w0}\t{w1}\t{focal}\t{nb}\t\n')
            stats[f'loci_{kind}'] += 1
        stats['genomes'] += 1
    print(dict(stats))


if __name__ == '__main__':
    main()
