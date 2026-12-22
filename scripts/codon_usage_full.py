#!/usr/bin/env python
"""Ranked codon usage per genome from Prodigal gene calls (GTDB genomes may lack NCBI CDS files).
Output JSON: assembly -> {amino acid or '*': [codons, most common first]}."""
import argparse, json, subprocess, tempfile
from collections import Counter, defaultdict
from pathlib import Path
from Bio import SeqIO
from Bio.Data.CodonTable import unambiguous_dna_by_id
T11 = unambiguous_dna_by_id[11]; FWD = dict(T11.forward_table); STOPS = set(T11.stop_codons)
ap = argparse.ArgumentParser(); ap.add_argument('--genomes', required=True); ap.add_argument('--accs', required=True)
ap.add_argument('--out', required=True); a = ap.parse_args()
res = {}
for acc in [l.strip() for l in open(a.accs) if l.strip()]:
    fna = list((Path(a.genomes) / acc).glob('GC[AF]_*_genomic.fna'))
    if not fna:
        continue
    with tempfile.TemporaryDirectory() as td:
        genes = Path(td) / 'g.fna'
        subprocess.run(['prodigal', '-i', str(fna[0]), '-d', str(genes), '-o', '/dev/null', '-q', '-p', 'single'], check=True)
        c = Counter()
        for r in SeqIO.parse(genes, 'fasta'):
            if 'partial=00' not in r.description:
                continue
            s = str(r.seq).upper()
            c.update(s[i:i + 3] for i in range(3, len(s), 3))  # skip start codon
    by = defaultdict(list)
    for cod, n in c.items():
        if cod in FWD: by[FWD[cod]].append((n, cod))
        elif cod in STOPS: by['*'].append((n, cod))
    res[acc] = {aa: [cod for n, cod in sorted(v, reverse=True)] for aa, v in by.items()}
json.dump(res, open(a.out, 'w'))
print(len(res), 'genomes')
