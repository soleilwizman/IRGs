#!/usr/bin/env python
"""Build pilot gene table, CDS checks and DNA windows for the IRG Evo 2 pilot.

Input: NCBI datasets folders (genome fna, genomic.gff, protein.faa) and a
gene list TSV (assembly, protein_id, role). Output (data/windows/):
  genes.tsv          one row per gene: coordinates, strand, window offsets
  short_8192.fa      8,192 nt window centred on the gene, gene-sense strand
  long_pm20k.fa      gene +/- 20,000 nt, gene-sense strand
  cds.fa / prot.fa   CDS nucleotides and the protein they translate to
"""
import argparse, csv, re, sys
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq

SHORT = 8192
FLANK = 20000


def parse_gff(gff):
    """protein_id -> (contig, start0, end, strand, locus_tag); merges multi-line CDS."""
    out = {}
    for line in open(gff):
        if line.startswith('#'):
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'CDS':
            continue
        attrs = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
        pid = attrs.get('protein_id')
        if not pid:
            continue
        s0, e = int(f[3]) - 1, int(f[4])
        if pid in out and out[pid][0] == f[0]:
            c, a, b, st, lt, n = out[pid]
            out[pid] = (c, min(a, s0), max(b, e), st, lt, n + 1)
        else:
            out[pid] = (f[0], s0, e, f[6], attrs.get('locus_tag', ''), 1)
    return out


def window(contig_len, a, b, size):
    """Window of `size` centred on [a,b), shifted inward at contig ends."""
    c = (a + b) // 2
    s = c - size // 2
    e = s + size
    if s < 0:
        s, e = 0, min(size, contig_len)
    if e > contig_len:
        e, s = contig_len, max(0, contig_len - size)
    return s, e


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--datasets', required=True, help='ncbi_dataset/data folder(s), comma-separated')
    ap.add_argument('--genes', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    roots = [Path(p) for p in a.datasets.split(',')]

    def asm_dir(acc):
        for r in roots:
            if (r / acc).is_dir():
                return r / acc
        sys.exit(f'missing assembly folder {acc}')

    genes = list(csv.DictReader(open(a.genes), delimiter='\t'))
    cache = {}
    rows, fa_short, fa_long, fa_cds, fa_prot = [], [], [], [], []
    for g in genes:
        acc, pid = g['assembly'], g['protein_id']
        if acc not in cache:
            d = asm_dir(acc)
            fna = next(p for p in d.glob('GC[AF]_*_genomic.fna'))
            cache[acc] = ({r.id: r.seq for r in SeqIO.parse(fna, 'fasta')},
                          parse_gff(d / 'genomic.gff'),
                          {r.id: str(r.seq) for r in SeqIO.parse(d / 'protein.faa', 'fasta')})
        contigs, gff, prots = cache[acc]
        contig, s0, e, strand, lt, nseg = gff[pid]
        cseq = contigs[contig]
        cds = cseq[s0:e]
        if strand == '-':
            cds = cds.reverse_complement()
        tr = str(cds.translate(table=11)).rstrip('*')
        ref = prots[pid]
        # alternative start codons translate to V/L; compare from residue 2
        ok = tr[1:] == ref[1:] and len(tr) == len(ref)
        ws, we = window(len(cseq), s0, e, SHORT)
        ls, le = max(0, s0 - FLANK), min(len(cseq), e + FLANK)

        def oriented(ws_, we_):
            w = cseq[ws_:we_]
            if strand == '-':
                w = w.reverse_complement()
                off = we_ - e  # CDS start offset in gene-sense window
            else:
                off = s0 - ws_
            return str(w).upper(), off

        sw, soff = oriented(ws, we)
        lw, loff = oriented(ls, le)
        assert sw[soff:soff + len(cds)] == str(cds).upper()
        assert lw[loff:loff + len(cds)] == str(cds).upper()
        name = f"{acc}|{pid}|{g['role']}"
        rows.append(dict(name=name, assembly=acc, protein_id=pid, role=g['role'],
                         genus=g.get('genus', ''), locus_tag=lt, contig=contig,
                         contig_len=len(cseq), start0=s0, end=e, strand=strand,
                         cds_len=len(cds), prot_len=len(ref), translation_ok=ok,
                         gff_segments=nseg,
                         short_start0=ws, short_end=we, short_len=len(sw), short_cds_off=soff,
                         long_start0=ls, long_end=le, long_len=len(lw), long_cds_off=loff,
                         long_left_flank=loff, long_right_flank=len(lw) - loff - len(cds)))
        fa_short.append(f'>{name}\n{sw}\n')
        fa_long.append(f'>{name}\n{lw}\n')
        fa_cds.append(f'>{name}\n{str(cds).upper()}\n')
        fa_prot.append(f'>{name}\n{ref}\n')
    for fn, recs in [('short_8192.fa', fa_short), ('long_pm20k.fa', fa_long),
                     ('cds.fa', fa_cds), ('prot.fa', fa_prot)]:
        (out / fn).write_text(''.join(recs))
    with open(out / 'genes.tsv', 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader(); w.writerows(rows)
    bad = [r['name'] for r in rows if not r['translation_ok']]
    print(f'{len(rows)} genes; translation mismatches: {bad or "none"}')
    for r in rows:
        print(r['name'], r['strand'], r['cds_len'], 'short', r['short_len'], 'long', r['long_len'],
              'flanks', r['long_left_flank'], r['long_right_flank'])


if __name__ == '__main__':
    main()
