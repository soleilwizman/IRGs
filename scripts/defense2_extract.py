#!/usr/bin/env python
"""A14 Stage 1, step 2: stream the GTDB r232 representative-protein archive once and write, per IRG genus,
the proteins of every species representative in that genus (headers '<genome>|<protein id>').
IRG genomes are skipped here (their pyrodigal proteins are used instead). Stdlib only."""
import argparse, csv, gzip, io, sys, tarfile, time
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--reps', required=True, help='genus_reps.tsv'); ap.add_argument('--out', required=True)
    a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    want = {r['genome']: r['gtdb_genus'] for r in csv.DictReader(open(a.reps), delimiter='\t') if r['is_irg_genome'] == '0'}
    fhs, seen, t0, n = {}, set(), time.time(), 0
    tf = tarfile.open(fileobj=sys.stdin.buffer, mode='r|')
    for m in tf:
        if not m.isfile() or not m.name.endswith('_protein.faa.gz'): continue
        n += 1
        g = m.name.split('/')[-1][:-len('_protein.faa.gz')]
        if g not in want: continue
        gen = want[g]
        if gen not in fhs: fhs[gen] = open(out / f'{gen}.faa', 'w')
        fh = fhs[gen]
        for line in io.StringIO(gzip.decompress(tf.extractfile(m).read()).decode()):
            fh.write('>' + g + '|' + line[1:].split()[0] + '\n' if line.startswith('>') else line)
        seen.add(g)
        if len(seen) % 500 == 0: print(f'{time.strftime("%H:%M:%S")} {len(seen)}/{len(want)} wanted genomes, {n} streamed', flush=True)
    for fh in fhs.values(): fh.close()
    missing = sorted(set(want) - seen)
    (out / 'missing.txt').write_text('\n'.join(missing) + '\n')
    print(f'EXTRACT_DONE {len(seen)}/{len(want)} genomes, {len(fhs)} genera, {n} streamed, {(time.time() - t0) / 60:.1f} min', flush=True)


if __name__ == '__main__':
    main()
