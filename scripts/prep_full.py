#!/usr/bin/env python
"""Full-run windows from GTDB selections: NCBI genome FASTA + Prodigal coordinates.

Input: selection TSVs from select_genes.py (genome, prot, contig, start, end, strand, genus, ...)
with a role per file, sets.faa (GTDB protein sequences), and a folder of NCBI genome FASTAs
(<GCA|GCF accession>/*.fna, from `datasets download genome accession ... --include genome`).
Output (same layout as prep_pilot.py): genes.tsv, short_8192.fa, long_pm20k.fa, cds.fa, prot.fa.
A gene whose CDS does not translate to its GTDB protein (from residue 2) is dropped and listed.
"""
import argparse, csv, sys
from pathlib import Path
from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).parent))
from prep_pilot import window, SHORT, FLANK  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--sets', required=True, help='role=path.tsv,... e.g. IRG=irg.tsv,CTRL=controls_noYchF.tsv')
    ap.add_argument('--faa', required=True)
    ap.add_argument('--genomes', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    prot = {}
    for r in SeqIO.parse(a.faa, 'fasta'):
        prot[r.id.rsplit('|', 1)[0]] = str(r.seq).rstrip('*')
    gdir = Path(a.genomes)
    cache, rows, bad, seen = {}, [], [], set()
    fas = {k: [] for k in ('short_8192.fa', 'long_pm20k.fa', 'cds.fa', 'prot.fa')}
    for spec in a.sets.split(','):
        role_default, path = spec.split('=', 1)
        for g in csv.DictReader(open(path), delimiter='\t'):
            role = g.get('role') or role_default
            if role_default == 'CTRL':
                role = 'CTRL'
            key = (g['prot'], role)
            if key in seen:
                continue
            seen.add(key)
            acc = g['genome'].split('_', 1)[1]
            if acc not in cache:
                fna = list((gdir / acc).glob('GC[AF]_*_genomic.fna'))
                cache[acc] = {r.id: r.seq for r in SeqIO.parse(fna[0], 'fasta')} if fna else None
            contigs = cache[acc]
            if contigs is None or g['contig'] not in contigs:
                bad.append((g['prot'], role, 'genome or contig missing')); continue
            cseq = contigs[g['contig']]
            s0, e, strand = int(g['start']) - 1, int(g['end']), g['strand']
            cds = cseq[s0:e]
            if strand == '-':
                cds = cds.reverse_complement()
            tr = str(cds.translate(table=11)).rstrip('*')
            ref = prot[g['prot']]
            if not (tr[1:] == ref[1:] and len(tr) == len(ref)):
                bad.append((g['prot'], role, 'translation mismatch')); continue
            ws, we = window(len(cseq), s0, e, SHORT)
            ls, le = max(0, s0 - FLANK), min(len(cseq), e + FLANK)

            def oriented(a_, b_):
                w = cseq[a_:b_]
                if strand == '-':
                    return str(w.reverse_complement()).upper(), b_ - e
                return str(w).upper(), s0 - a_
            sw, soff = oriented(ws, we); lw, loff = oriented(ls, le)
            if len(sw) < SHORT:
                bad.append((g['prot'], role, f'contig shorter than {SHORT}')); continue
            assert sw[soff:soff + len(cds)] == str(cds).upper()
            name = f"{acc}|{g['prot'].split('|', 1)[1]}|{role}"
            rows.append(dict(name=name, assembly=acc, protein_id=g['prot'].split('|', 1)[1], role=role,
                             genus=g['genus'], phylum=g.get('phylum', ''), new_vs_r220=g.get('new_vs_r220', ''),
                             contig=g['contig'], contig_len=len(cseq), start0=s0, end=e, strand=strand,
                             cds_len=len(cds), prot_len=len(ref), translation_ok=True,
                             short_start0=ws, short_end=we, short_len=len(sw), short_cds_off=soff,
                             long_start0=ls, long_end=le, long_len=len(lw), long_cds_off=loff,
                             long_left_flank=loff, long_right_flank=len(lw) - loff - len(cds)))
            fas['short_8192.fa'].append(f'>{name}\n{sw}\n'); fas['long_pm20k.fa'].append(f'>{name}\n{lw}\n')
            fas['cds.fa'].append(f'>{name}\n{str(cds).upper()}\n'); fas['prot.fa'].append(f'>{name}\n{ref}\n')
    for fn, recs in fas.items():
        (out / fn).write_text(''.join(recs))
    with open(out / 'genes.tsv', 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
    with open(out / 'dropped.tsv', 'w') as fh:
        fh.write('prot\trole\treason\n' + ''.join(f'{p}\t{r}\t{why}\n' for p, r, why in bad))
    from collections import Counter
    print(f'{len(rows)} genes kept', dict(Counter(r['role'] for r in rows)), f'| dropped {len(bad)}',
          dict(Counter(why for _, _, why in bad)))


if __name__ == '__main__':
    main()
