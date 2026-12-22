#!/usr/bin/env python
"""Experiment 3, deletion arm: genomic windows for animal IRGs from NCBI.

For each (GeneID, RefSeq protein): gene esummary -> genomic location; efetch the region
(+-12 kb) as GenBank with features; take the CDS whose protein_id matches; rebuild the
CDS from its exons, translate and compare with the protein. Writes, per gene, the region
sequence in gene-sense orientation, the genomic offset of every CDS nucleotide in that
sequence (so a codon can be found even across introns), and the protein.
"""
import argparse, json, time, urllib.parse, urllib.request
from io import StringIO
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq

EU = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
FLANK = 12000


def get(endpoint, **params):
    params['tool'] = 'irg-evo2-prep'
    url = EU + endpoint + '?' + urllib.parse.urlencode(params)
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                out = r.read().decode()
            time.sleep(0.4)
            return out
        except Exception:
            time.sleep(2 + 3 * attempt)
    raise RuntimeError(url)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genes', required=True, help='tsv: label geneid protein insertion_group')
    ap.add_argument('--out', required=True)
    a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    meta = {}
    for line in open(a.genes):
        if line.startswith('#') or not line.strip():
            continue
        label, geneid, prot_acc, group = line.split('\t')[:4]
        s = json.loads(get('esummary.fcgi', db='gene', id=geneid, retmode='json'))
        gi = s['result'][geneid]['genomicinfo'][0]
        acc, g0, g1 = gi['chraccver'], int(gi['chrstart']), int(gi['chrstop'])
        lo, hi = min(g0, g1), max(g0, g1)
        start, stop = max(1, lo + 1 - FLANK), hi + 1 + FLANK
        gb = get('efetch.fcgi', db='nuccore', id=acc, seq_start=start, seq_stop=stop, rettype='gbwithparts', retmode='text')
        rec = SeqIO.read(StringIO(gb), 'genbank')
        cds = [f for f in rec.features if f.type == 'CDS' and any(x.split('.')[0] == prot_acc.split('.')[0] for x in f.qualifiers.get('protein_id', []))]
        if not cds:
            print('NO CDS', label, prot_acc); continue
        f = cds[0]
        prot = f.qualifiers['translation'][0]
        strand = f.location.strand
        # nucleotide positions (0-based in rec) of each CDS base, in coding order
        pos = [int(p) for part in (f.location.parts if strand == 1 else f.location.parts) for p in
               (range(part.start, part.end) if strand == 1 else range(part.end - 1, part.start - 1, -1))]
        seq = str(rec.seq).upper()
        if strand == -1:
            seq = str(Seq(seq).reverse_complement()); L = len(seq)
            pos = [L - 1 - p for p in pos]
        cds_nt = ''.join(seq[p] for p in pos)
        tr = str(Seq(cds_nt).translate(table=1)).rstrip('*')
        ident = sum(x == y for x, y in zip(tr[1:], prot[1:])) / max(len(tr), len(prot)) if len(tr) == len(prot) else 0.0
        ok = ident >= 0.99  # genome vs RefSeq protein may differ at a few sites
        exons = len(f.location.parts)
        # exon index of each CDS base
        ex_of, k = [], 0
        parts = list(f.location.parts)
        for i, part in enumerate(parts):
            ex_of += [i] * (part.end - part.start)
        (out / f'{label}.fa').write_text(f'>{label}\n{seq}\n')
        meta[label] = dict(geneid=geneid, protein=prot_acc, group=group, contig=acc, region_start1=start,
                           strand=strand, n_exons=exons, translation_ok=ok, translation_identity=ident, prot=prot, cds_nt=cds_nt, cds_pos=pos, exon_of_cds_base=ex_of,
                           region_len=len(seq))
        print(f'{label:12s} {acc} exons {exons:2d} ok {ok} ident {ident:.3f} len {len(prot)} region {len(seq)}')
    json.dump(meta, open(out / 'animal_genes.json', 'w'))


if __name__ == '__main__':
    main()
