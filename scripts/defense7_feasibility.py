"""A19 feasibility (no outcome data): complete genomes in GTDB r232 within IRG genera, from species not yet used."""
import csv, gzip, sys
from collections import Counter
meta = sys.argv[1]
gen = {r['gtdb_genus'] for r in csv.DictReader(open('data/defense2/irg_genome_genus.tsv'), delimiter='\t')}
gen |= {r['gtdb_genus'] for r in csv.DictReader(open('data/defense5/irg_genome_genus.tsv'), delimiter='\t')}
used_asm = {r['assembly'] for f in ('data/defense2/irg_genome_genus.tsv', 'data/defense5/irg_genome_genus.tsv') for r in csv.DictReader(open(f), delimiter='\t')}
used_sp, rows = set(), []
with gzip.open(meta, 'rt') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        acc = r['accession'][3:]; tax = r['gtdb_taxonomy'].split(';'); g = tax[5]; sp = tax[6]
        if acc in used_asm: used_sp.add(sp)
        if g in gen: rows.append((acc, g, sp, r['ncbi_assembly_level'], r['gtdb_representative'], r['contig_count'], r['checkm2_completeness'], r['checkm2_contamination']))
lv = Counter(x[3] for x in rows)
comp = [x for x in rows if x[3] in ('Complete Genome', 'Chromosome') and x[2] not in used_sp]
print('IRG genera', len(gen), '; genomes in them', len(rows), dict(lv))
print('complete/chromosome genomes from unused species:', len(comp), '; species', len({x[2] for x in comp}), '; genera', len({x[1] for x in comp}))
print('top genera:', Counter(x[1] for x in comp).most_common(12))
lowc = [x for x in rows if x[2] not in used_sp and x[3] not in ('Complete Genome', 'Chromosome') and x[5].isdigit() and int(x[5]) <= 50]
print('<=50-contig drafts from unused species:', len(lowc), '; species', len({x[2] for x in lowc}))
