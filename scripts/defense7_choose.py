#!/usr/bin/env python
"""A19 R1 step 2 (before any defense call exists): choose one IRG-carrying genome per species (fewest contigs, then lowest
accession), list its IRGs as loci, the GTDB representatives to drop from genus_faa, the R2b genome pool, and the power figure
(expected loci with a defense gene if they behave like Stage 1 IRGs, q = 0.0102 per neighbour within +-10 genes).
Usage: defense7_choose.py <gtdb metadata gz> <defense7 output dir on scratch>"""
import csv, gzip, json, sys
from collections import Counter, defaultdict
from pathlib import Path

Q, NEIGH = 0.0102, 10
meta, O = sys.argv[1], Path(sys.argv[2]); D = Path('data/defense7')
gen = {r['accession']: r for r in csv.DictReader(open(D / 'genomes.tsv'), delimiter='\t')}
calls = [r for r in csv.DictReader(open(O / 'irg_calls.tsv'), delimiter='\t') if r['is_irg'] == '1']
stats = json.load(open(O / 'call_stats.json'))
called = {p.stem for p in (O / 'genes').glob('*.tsv')} - set(stats.get('failed', {}))
irg_by_asm = defaultdict(list)
for r in calls: irg_by_asm[r['assembly']].append(r['gene'])
key = lambda a: (int(gen[a]['contigs']), a)
by_sp = defaultdict(list)
for a in called: by_sp[gen[a]['species']].append(a)
chosen, r2b = {}, {}
for sp, asms in by_sp.items():
    pos = sorted((a for a in asms if a in irg_by_asm), key=key)
    if pos: chosen[sp] = pos[0]
    r2b[sp] = (pos[0], 1) if pos else (sorted(asms, key=key)[0], 0)
# genera with both kinds (for R2b)
kinds = defaultdict(set)
for sp, (a, k) in r2b.items(): kinds[gen[a]['genus']].add(k)
both = {g for g, k in kinds.items() if k == {0, 1}}

# species representatives to drop from genus_faa (species that contribute a new genome)
rep_of = {}
with gzip.open(meta, 'rt') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        if r['gtdb_representative'] == 't': rep_of[r['gtdb_taxonomy'].split(';')[6]] = r['accession']
drop = sorted(rep_of[sp] for sp in chosen if sp in rep_of)

# genes of the chosen genomes, loci, availability
hdr = 'gene\tassembly\tgenus\tphylum\tcontig\tidx\tn_on_contig\tstart1\tend\tstrand\tlength\tpartial\n'
by_gene, avail = {}, {}
with open(O / 'genes.tsv', 'w') as gt:
    gt.write(hdr)
    for sp, a in sorted(chosen.items()):
        want = set(irg_by_asm[a])
        for line in open(O / 'genes' / f'{a}.tsv'):
            gt.write(line)
            f = line.split('\t')
            if f[0] in want:
                i, n = int(f[5]), int(f[6]); by_gene[f[0]] = f; avail[f[0]] = min(i, NEIGH) + min(n - 1 - i, NEIGH)
with open(O / 'irg_loci.tsv', 'w') as lt, open(D / 'irg_loci.tsv', 'w') as lt2:
    for fh in (lt, lt2): fh.write('irg_name\tprotein_id\tassembly\tgenus\tphylum\tgene\tspecies\n')
    for sp, a in sorted(chosen.items()):
        for g in sorted(irg_by_asm[a]):
            pid = g.split('|', 1)[1]; gs = gen[a]['genus']
            for fh in (lt, lt2): fh.write(f"{a}|{pid}|IRG\t{pid}\t{a}\t{gs[3:]}\t{gen[a]['phylum'][3:]}\t{g}\t{sp}\n")
with open(D / 'irg_genome_genus.tsv', 'w') as fh:
    fh.write('assembly\tgtdb_genus\n'); [fh.write(f'{a}\t{gen[a]["genus"]}\n') for a in sorted(chosen.values())]
open(D / 'drop_reps.txt', 'w').write(''.join(x + '\n' for x in drop))
with open(D / 'r2b_genomes.tsv', 'w') as fh:
    fh.write('assembly\tspecies\tgenus\tirg\tcontigs\n')
    for sp, (a, k) in sorted(r2b.items()):
        if gen[a]['genus'] in both: fh.write(f"{a}\t{sp}\t{gen[a]['genus']}\t{k}\t{gen[a]['contigs']}\n")
exp = sum(1 - (1 - Q) ** v for v in avail.values())
av = sorted(avail.values()); med = av[len(av) // 2] if av else 0
out = dict(genomes_called=len(called), irg_genomes=len(irg_by_asm), species=len(by_sp), irg_species=len(chosen),
           irg_loci=len(by_gene), genera_with_loci=len({gen[a]['genus'] for a in chosen.values()}),
           loci_per_genus=Counter(gen[a]['genus'] for a in chosen.values() for _ in irg_by_asm[a]).most_common(),
           reps_dropped=len(drop), chosen_without_rep=sum(sp not in rep_of for sp in chosen),
           median_neighbours=med, expected_loci_with_defense_if_like_stage1=round(exp, 2),
           underpowered=exp < 10, r2b_genera=len(both), r2b_irg_species=sum(1 for sp, (a, k) in r2b.items() if k and gen[a]['genus'] in both),
           r2b_non_irg_species=sum(1 for sp, (a, k) in r2b.items() if not k and gen[a]['genus'] in both))
json.dump(out, open(D / 'power.json', 'w'), indent=1); print(json.dumps(out, indent=1))
