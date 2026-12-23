"""A19 R1/R2b genome pool: GTDB r232 genomes in the 119 IRG genera, species with no Stage 1/held-out IRG genome,
Complete Genome/Chromosome or <= 50 contigs, CheckM2 completeness >= 90 and contamination <= 5.
Writes data/defense7/genomes.tsv and data/defense7/accessions.txt."""
import csv, gzip, sys
from collections import Counter
from pathlib import Path
meta = sys.argv[1]; O = Path('data/defense7'); O.mkdir(parents=True, exist_ok=True)
gen = {r['gtdb_genus'] for f in ('data/defense2/irg_genome_genus.tsv', 'data/defense5/irg_genome_genus.tsv') for r in csv.DictReader(open(f), delimiter='\t')}
used_asm = {r['assembly'] for f in ('data/defense2/irg_genome_genus.tsv', 'data/defense5/irg_genome_genus.tsv') for r in csv.DictReader(open(f), delimiter='\t')}
rows, used_sp = [], set()
with gzip.open(meta, 'rt') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        acc = r['accession'][3:]; tax = r['gtdb_taxonomy'].split(';')
        if acc in used_asm: used_sp.add(tax[6])
        if tax[5] in gen: rows.append(dict(accession=acc, gtdb_id=r['accession'], genus=tax[5], species=tax[6], phylum=tax[1],
                                           level=r['ncbi_assembly_level'], contigs=r['contig_count'], completeness=r['checkm2_completeness'],
                                           contamination=r['checkm2_contamination'], is_rep=r['gtdb_representative']))
def ok(x):
    try: c, cm, ct = int(x['contigs']), float(x['completeness']), float(x['contamination'])
    except ValueError: return False
    return x['species'] not in used_sp and (x['level'] in ('Complete Genome', 'Chromosome') or c <= 50) and cm >= 90 and ct <= 5
keep = [x for x in rows if ok(x)]
with open(O / 'genomes.tsv', 'w') as fh:
    w = csv.DictWriter(fh, fieldnames=list(keep[0]), delimiter='\t'); w.writeheader(); w.writerows(keep)
open(O / 'accessions.txt', 'w').write(''.join(x['accession'] + '\n' for x in keep))
print('genomes', len(keep), 'species', len({x['species'] for x in keep}), 'genera', len({x['genus'] for x in keep}),
      'levels', dict(Counter(x['level'] for x in keep)))
