#!/usr/bin/env python
"""A14 Stage 1, step 1: whole-genome pyrodigal gene calls (as in 2a) for every genome holding a scored IRG.
Per genome: prot/<asm>.faa (prodigal-style headers, contig order) and prot/<asm>.gff for PADLOC.
Also genes.tsv (one row per called gene) and irg_loci.tsv (focal IRG gene of each scored IRG)."""
import argparse, csv
from collections import defaultdict
from pathlib import Path
import pyrodigal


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
    ap.add_argument('--genes', required=True); ap.add_argument('--genomes', required=True); ap.add_argument('--out', required=True)
    a = ap.parse_args(); out = Path(a.out); (out / 'prot').mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(a.genes), delimiter='\t'))
    by_asm = defaultdict(list)
    for g in rows:
        if g['role'] == 'IRG': by_asm[g['assembly']].append(g)
    gt = open(out / 'genes.tsv', 'w'); gt.write('gene\tassembly\tgenus\tphylum\tcontig\tidx\tn_on_contig\tstart1\tend\tstrand\tlength\n')
    lt = open(out / 'irg_loci.tsv', 'w'); lt.write('irg_name\tprotein_id\tassembly\tgenus\tphylum\tgene\n')
    stats = defaultdict(int)
    for asm in sorted(by_asm):
        fn = list((Path(a.genomes) / asm).glob('GC[AF]_*_genomic.fna'))
        if len(fn) != 1: stats['no_genome'] += 1; continue
        contigs = read_fasta(fn[0])
        gf = pyrodigal.GeneFinder(meta=False)
        gf.train(*[s.encode() for s in contigs.values() if len(s) >= 1000], translation_table=11)
        genus, phylum = by_asm[asm][0]['genus'], by_asm[asm][0]['phylum']
        faa, gff = [], ['##gff-version 3']; index = {}
        for c, s in contigs.items():
            called = sorted(([gn.begin, gn.end, gn.strand, gn.translate(translation_table=11).rstrip('*')] for gn in gf.find_genes(s.encode())),
                            key=lambda x: x[0])
            for i, (b, e, st, p) in enumerate(called):
                gid = f'{c}_{i + 1}'
                faa.append(f'>{gid} # {b} # {e} # {st} # ID={gid}\n{p}\n')
                gff.append(f'{c}\tpyrodigal\tCDS\t{b}\t{e}\t.\t{"+" if st == 1 else "-"}\t0\tID={gid};')
                gt.write(f'{asm}|{gid}\t{asm}\t{genus}\t{phylum}\t{c}\t{i}\t{len(called)}\t{b}\t{e}\t{st}\t{len(p)}\n')
                index[(c, st, b if st == -1 else e)] = gid
            stats['genes'] += len(called)
        (out / 'prot' / f'{asm}.faa').write_text(''.join(faa)); (out / 'prot' / f'{asm}.gff').write_text('\n'.join(gff) + '\n')
        for g in by_asm[asm]:
            st = 1 if g['strand'] == '+' else -1
            key = (g['contig'], st, int(g['start0']) + 1 if st == -1 else int(g['end']))
            if key in index:
                lt.write(f"{g['name']}\t{g['protein_id']}\t{asm}\t{genus}\t{phylum}\t{asm}|{index[key]}\n"); stats['irg_matched'] += 1
            else:
                stats['irg_unmatched'] += 1
        stats['genomes'] += 1
    print(dict(stats))


if __name__ == '__main__':
    main()
