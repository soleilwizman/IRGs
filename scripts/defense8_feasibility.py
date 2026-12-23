"""A20 feasibility (no outcome data): genomes per known IRG-carrying species in GTDB r232 passing the quality filter
(CheckM2 >= 90 / <= 5; NCBI Complete/Chromosome or <= 100 contigs)."""
import csv, gzip, sys
from collections import Counter
meta = sys.argv[1]
irg_asm = set()
for f in ('data/defense2/irg_genome_genus.tsv', 'data/defense5/irg_genome_genus.tsv', 'data/defense7/irg_genome_genus.tsv'):
    irg_asm |= {r['assembly'] for r in csv.DictReader(open(f), delimiter='\t')}
rows, sp_of = [], {}
with gzip.open(meta, 'rt') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        sp = r['gtdb_taxonomy'].split(';')[6]; a = r['accession'][3:]
        if a in irg_asm: sp_of[a] = sp
        rows.append((sp, r['ncbi_assembly_level'], r['contig_count'], r['checkm2_completeness'], r['checkm2_contamination']))
irg_sp = set(sp_of.values())
def ok(lv, c, cm, ct):
    try: return float(cm) >= 90 and float(ct) <= 5 and (lv in ('Complete Genome', 'Chromosome') or int(c) <= 100)
    except ValueError: return False
n = Counter(sp for sp, *x in rows if sp in irg_sp and ok(*x))
print('IRG species', len(irg_sp), 'with >=1 passing genome', len(n))
for k in (5, 10, 20, 50, 100, 300):
    s = [x for x in n if n[x] >= k]; print(f'>= {k} genomes: {len(s)} species, {sum(n[x] for x in s)} genomes, capped@300 {sum(min(300, n[x]) for x in s)}')
print(n.most_common(40))
