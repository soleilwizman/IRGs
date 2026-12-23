#!/usr/bin/env python
"""A19 R1 step 1: whole-genome pyrodigal calls (single mode, trained per genome on contigs >= 1,000 nt, as in A14) for every
downloaded genome, then hmmsearch with irg_search_5.hmm (-T 20 --domT 10, as in the GTDB search) and the A2 IRG rule:
IIGP full score >= 60, length 300-450 aa, first IIGP alignment start <= 120, complete gene (partial = 00).
Per genome: prot/<asm>.faa, prot/<asm>.gff, genes/<asm>.tsv. Then irg_calls.tsv and call_stats.json in --out."""
import argparse, csv, json, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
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


def call_one(job):
    asm, fna, out, genus, phylum = job
    out = Path(out); done = out / 'genes' / f'{asm}.tsv'
    if done.exists() and done.stat().st_size > 0: return asm, 'cached'
    contigs = read_fasta(fna)
    train = [s.encode() for s in contigs.values() if len(s) >= 1000]
    gf = pyrodigal.GeneFinder(meta=False)
    try:
        gf.train(*train, translation_table=11)
    except Exception as e:  # noqa: BLE001
        return asm, f'train_fail: {e}'
    faa, gff, gt = [], ['##gff-version 3'], []
    for c, s in contigs.items():
        called = sorted(([g.begin, g.end, g.strand, g.translate(translation_table=11).rstrip('*'), f'{int(g.partial_begin)}{int(g.partial_end)}']
                         for g in gf.find_genes(s.encode())), key=lambda x: x[0])
        for i, (b, e, st, p, part) in enumerate(called):
            gid = f'{c}_{i + 1}'
            faa.append(f'>{gid} # {b} # {e} # {st} # ID={gid};partial={part}\n{p}\n')
            gff.append(f'{c}\tpyrodigal\tCDS\t{b}\t{e}\t.\t{"+" if st == 1 else "-"}\t0\tID={gid};')
            gt.append(f'{asm}|{gid}\t{asm}\t{genus}\t{phylum}\t{c}\t{i}\t{len(called)}\t{b}\t{e}\t{st}\t{len(p)}\t{part}\n')
    (out / 'prot' / f'{asm}.faa').write_text(''.join(faa)); (out / 'prot' / f'{asm}.gff').write_text('\n'.join(gff) + '\n')
    tmp = done.with_suffix('.tmp'); tmp.write_text(''.join(gt)); os.replace(tmp, done)
    return asm, 'ok'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genomes', required=True, help='data/defense7/genomes.tsv'); ap.add_argument('--fna-root', required=True)
    ap.add_argument('--out', required=True); ap.add_argument('--hmm', required=True); ap.add_argument('--cpu', type=int, default=48)
    ap.add_argument('--chunk', type=int, default=400)
    a = ap.parse_args(); out = Path(a.out)
    for d in ('prot', 'genes', 'hmm'): (out / d).mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(a.genomes), delimiter='\t'))
    jobs, missing = [], []
    for r in rows:
        d = Path(a.fna_root) / r['accession']; fn = sorted(d.glob('*_genomic.fna')) if d.exists() else []
        if len(fn) != 1: missing.append(r['accession']); continue
        jobs.append((r['accession'], str(fn[0]), str(out), r['genus'], r['phylum']))
    status = {}
    with ProcessPoolExecutor(a.cpu) as ex:
        for i, (asm, s) in enumerate(ex.map(call_one, jobs, chunksize=4)):
            status[asm] = s
            if i % 500 == 0: print(f'called {i}/{len(jobs)}', flush=True)
    ok = sorted(a_ for a_, s in status.items() if s in ('ok', 'cached'))
    # hmmsearch in chunks of genomes (genome-prefixed ids)
    for k in range(0, len(ok), a.chunk):
        tbl, dom = out / 'hmm' / f'c{k:05d}.tbl', out / 'hmm' / f'c{k:05d}.domtbl'
        if dom.exists() and dom.stat().st_size > 0 and tbl.exists(): continue
        faa = out / 'hmm' / f'c{k:05d}.faa'
        with open(faa, 'w') as fh:
            for asm in ok[k:k + a.chunk]:
                for line in open(out / 'prot' / f'{asm}.faa'):
                    fh.write(f'>{asm}|{line[1:]}' if line.startswith('>') else line)
        r = subprocess.run(['hmmsearch', '--cpu', str(a.cpu), '-T', '20', '--domT', '10', '--noali', '--tblout', str(tbl),
                            '--domtblout', str(dom), a.hmm, str(faa)], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        faa.unlink()
        if r.returncode: sys.exit(f'hmmsearch failed on chunk {k}: {r.stderr[:400]}')
        print(f'hmmsearch chunk {k}', flush=True)
    full, start = {}, {}
    for f in sorted((out / 'hmm').glob('*.tbl')):
        for line in open(f):
            if line[0] == '#': continue
            x = line.split()
            if x[2] == 'IIGP': full[x[0]] = float(x[5])
    for f in sorted((out / 'hmm').glob('*.domtbl')):
        for line in open(f):
            if line[0] == '#': continue
            x = line.split()
            if x[3] == 'IIGP': start[x[0]] = min(start.get(x[0], 10 ** 9), int(x[17]))
    need = {p.split('|')[0] for p, s in full.items() if s >= 60}
    gene = {}
    for asm in need:
        for line in open(out / 'genes' / f'{asm}.tsv'):
            f = line.rstrip('\n').split('\t'); gene[f[0]] = (int(f[10]), f[11])
    n_irg = 0
    with open(out / 'irg_calls.tsv', 'w') as fh:
        fh.write('gene\tassembly\tiigp_score\tlength\tiigp_ali_from\tpartial\tis_irg\n')
        for p in sorted(full):
            if full[p] < 60: continue
            L, part = gene[p]; st = start.get(p, 10 ** 9)
            irg = 300 <= L <= 450 and st <= 120 and part == '00'; n_irg += irg
            fh.write(f'{p}\t{p.split("|")[0]}\t{full[p]}\t{L}\t{st}\t{part}\t{int(irg)}\n')
    stats = dict(listed=len(rows), missing_fasta=len(missing), called=len(ok),
                 failed={a_: s for a_, s in status.items() if s not in ('ok', 'cached')}, iigp60=sum(s >= 60 for s in full.values()),
                 irg_genes=n_irg, missing=missing[:50])
    json.dump(stats, open(out / 'call_stats.json', 'w'), indent=1); print(json.dumps({k: v for k, v in stats.items() if k != 'missing'}, indent=1))
    print('== CALL_DONE')


if __name__ == '__main__':
    main()
