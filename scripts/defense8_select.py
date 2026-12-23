"""A20 genome list: all GTDB r232 genomes of known IRG species with >= 10 genomes passing CheckM2 >= 90 / <= 5 and
NCBI Complete/Chromosome or <= 100 contigs. Writes data/defense8/{genomes.tsv, accessions.txt}."""
import csv, gzip, sys
from collections import Counter
from pathlib import Path
meta = sys.argv[1]; O = Path('data/defense8'); O.mkdir(parents=True, exist_ok=True)
irg_asm = set()
for f in ('data/defense2/irg_genome_genus.tsv', 'data/defense5/irg_genome_genus.tsv', 'data/defense7/irg_genome_genus.tsv'):
    irg_asm |= {r['assembly'] for r in csv.DictReader(open(f), delimiter='\t')}
rows, irg_sp = [], set()
with gzip.open(meta, 'rt') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        tax = r['gtdb_taxonomy'].split(';'); a = r['accession'][3:]
        if a in irg_asm: irg_sp.add(tax[6])
        rows.append(dict(accession=a, gtdb_id=r['accession'], genus=tax[5], species=tax[6], phylum=tax[1], level=r['ncbi_assembly_level'],
                         contigs=r['contig_count'], completeness=r['checkm2_completeness'], contamination=r['checkm2_contamination']))
def ok(x):
    try: return float(x['completeness']) >= 90 and float(x['contamination']) <= 5 and (x['level'] in ('Complete Genome', 'Chromosome') or int(x['contigs']) <= 100)
    except ValueError: return False
keep = [x for x in rows if x['species'] in irg_sp and ok(x)]
n = Counter(x['species'] for x in keep); keep = [x for x in keep if n[x['species']] >= 10]
with open(O / 'genomes.tsv', 'w') as fh:
    w = csv.DictWriter(fh, fieldnames=list(keep[0]), delimiter='\t'); w.writeheader(); w.writerows(keep)
open(O / 'accessions.txt', 'w').write(''.join(x['accession'] + '\n' for x in keep))
print(len(keep), 'genomes,', len({x['species'] for x in keep}), 'species')
