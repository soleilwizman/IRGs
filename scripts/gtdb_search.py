#!/usr/bin/env python
"""Stream the GTDB representative-protein archive once and search it with several HMMs.

The archive is a tar.gz of per-genome *_protein.faa.gz files. Genomes are batched into
chunk FASTA files on node-local disk (headers prefixed with the genome accession), each
chunk is searched with hmmsearch in a worker thread, the hit sequences are kept, and the
chunk is deleted. Output: hits.tbl, hits.domtbl (hmmsearch formats, genome-prefixed ids),
hits.faa (sequences of every protein with any hit), genomes.tsv (genome, domain, n_proteins).
Stdlib only, plus hmmsearch on PATH.
"""
import argparse, gzip, io, os, subprocess, sys, tarfile, threading, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def search_chunk(i, faa, hmm, out, cpu, T, domT):
    tbl, dom = out / f'chunk{i:05d}.tbl', out / f'chunk{i:05d}.dom'
    r = subprocess.run(['hmmsearch', '--cpu', str(cpu), '-T', str(T), '--domT', str(domT), '--noali',
                        '--tblout', str(tbl), '--domtblout', str(dom), str(hmm), str(faa)],
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if r.returncode:
        raise RuntimeError(f'hmmsearch failed on chunk {i}: {r.stderr[:500]}')
    hits = {l.split()[0] for l in open(tbl) if not l.startswith('#')}
    keep = []
    if hits:
        name, buf = None, []
        for line in open(faa):
            if line.startswith('>'):
                if name in hits:
                    keep.append(''.join(buf))
                name, buf = line[1:].split()[0], [line]
            else:
                buf.append(line)
        if name in hits:
            keep.append(''.join(buf))
    (out / f'chunk{i:05d}.faa').write_text(''.join(keep))
    os.remove(faa)
    return i, len(hits)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stream', default='-', help="decompressed tar stream (default stdin, e.g. from pigz -dc)")
    ap.add_argument('--hmm', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--tmp', required=True, help='node-local scratch for chunk files')
    ap.add_argument('--domains', default='bacteria')
    ap.add_argument('--chunk-genomes', type=int, default=1500)
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--cpu-per-worker', type=int, default=2)
    ap.add_argument('-T', type=float, default=20.0)
    ap.add_argument('--domT', type=float, default=10.0)
    ap.add_argument('--limit-genomes', type=int, default=0, help='stop after N genomes (testing)')
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    tmp = Path(a.tmp); tmp.mkdir(parents=True, exist_ok=True)
    want = set(a.domains.split(','))
    src = sys.stdin.buffer if a.stream == '-' else open(a.stream, 'rb')
    tf = tarfile.open(fileobj=src, mode='r|')
    pool = ThreadPoolExecutor(max_workers=a.workers)
    sem = threading.Semaphore(a.workers * 2)  # bound chunk files waiting on disk
    futs, gen_rows = [], []
    ci, ng, fh, cur, t0 = 0, 0, None, None, time.time()

    def submit(path, i):
        sem.acquire()
        f = pool.submit(search_chunk, i, path, Path(a.hmm), out, a.cpu_per_worker, a.T, a.domT)
        f.add_done_callback(lambda _: sem.release())
        futs.append(f)

    for m in tf:
        if not m.isfile() or not m.name.endswith('_protein.faa.gz'):
            continue
        dom = m.name.split('/')[-2]
        if dom not in want:
            continue
        g = m.name.split('/')[-1][:-len('_protein.faa.gz')]
        data = gzip.decompress(tf.extractfile(m).read()).decode()
        if fh is None:
            cur = tmp / f'chunk{ci:05d}.in.faa'; fh = open(cur, 'w')
        n = 0
        for line in io.StringIO(data):
            if line.startswith('>'):
                fh.write('>' + g + '|' + line[1:]); n += 1
            else:
                fh.write(line)
        gen_rows.append(f'{g}\t{dom}\t{n}\n')
        ng += 1
        if ng % a.chunk_genomes == 0:
            fh.close(); fh = None; submit(cur, ci); ci += 1
            print(f'{time.strftime("%H:%M:%S")} {ng} genomes streamed, {ci} chunks submitted, '
                  f'{sum(f.done() for f in futs)} done', flush=True)
        if a.limit_genomes and ng >= a.limit_genomes:
            break
    if fh is not None:
        fh.close(); submit(cur, ci); ci += 1
    nh = 0
    for f in futs:
        nh += f.result()[1]
    pool.shutdown()
    for ext, name in (('tbl', 'hits.tbl'), ('dom', 'hits.domtbl'), ('faa', 'hits.faa')):
        with open(out / name, 'w') as o:
            for i in range(ci):
                p = out / f'chunk{i:05d}.{ext}'
                for line in open(p):
                    if ext == 'faa' or not line.startswith('#'):
                        o.write(line)
                os.remove(p)
    (out / 'genomes.tsv').write_text('genome\tdomain\tn_proteins\n' + ''.join(gen_rows))
    print(f'GTDB_SEARCH_DONE {ng} genomes, {ci} chunks, {nh} hit proteins, {(time.time() - t0) / 60:.1f} min', flush=True)


if __name__ == '__main__':
    main()
