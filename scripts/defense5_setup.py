"""A18 H: inputs for the held-out replication (the 29 IRGs dropped by A7). Runs where the GTDB metadata is.
Writes data/defense5/{heldout_genes.tsv, genus_reps.tsv, irg_genome_genus.tsv, new_genera.txt}."""
import csv, gzip, sys
from pathlib import Path
meta = sys.argv[1]; out = Path('data/defense5'); out.mkdir(parents=True, exist_ok=True)
irg = list(csv.DictReader(open('data/full_sets/irg.tsv'), delimiter='\t'))
used = {L['protein_id'] for L in csv.DictReader(open('data/defense2/irg_loci_ids.tsv'), delimiter='\t')}
held = [r for r in irg if r['prot'].split('|')[1] not in used]
s217 = {r['assembly'] for r in csv.DictReader(open('data/defense2/irg_genome_genus.tsv'), delimiter='\t')}
old_genera = {r['gtdb_genus'] for r in csv.DictReader(open('data/defense2/genus_reps.tsv'), delimiter='\t')}
acc = lambda g: g.replace('RS_', '').replace('GB_', '')
held_acc = {acc(r['genome']) for r in held}
rows = {}; genus_of = {}
with gzip.open(meta, 'rt') as fh:
    rd = csv.DictReader(fh, delimiter='\t')
    for r in rd:
        g = r['accession']; gen = r['gtdb_taxonomy'].split(';')[5]
        genus_of[acc(g)] = gen
        if r['gtdb_representative'] == 't': rows[g] = gen
held_gen = {genus_of[a] for a in held_acc}
with open(out / 'heldout_genes.tsv', 'w') as fh:
    fh.write('name\tassembly\tprotein_id\trole\tgenus\tphylum\tcontig\tstart0\tend\tstrand\n')
    for r in held:
        a = acc(r['genome'])
        fh.write(f"{a}|{r['prot'].split('|')[1]}|IRG\t{a}\t{r['prot'].split('|')[1]}\tIRG\t{r['genus']}\t{r['phylum']}\t{r['contig']}\t{int(r['start']) - 1}\t{r['end']}\t{r['strand']}\n")
with open(out / 'genus_reps.tsv', 'w') as fh:
    fh.write('genome\tgtdb_genus\tis_irg_genome\tassembly\n')
    for g, gen in sorted(rows.items()):
        if gen in held_gen:
            a = acc(g); fh.write(f"{g}\t{gen}\t{int(a in held_acc or a in s217)}\t{a}\n")
with open(out / 'irg_genome_genus.tsv', 'w') as fh:
    fh.write('assembly\tgtdb_genus\n'); [fh.write(f'{a}\t{genus_of[a]}\n') for a in sorted(held_acc)]
new = sorted(held_gen - old_genera); open(out / 'new_genera.txt', 'w').write('\n'.join(new) + '\n')
print(f'held-out IRGs {len(held)} in {len(held_acc)} genomes; genera {len(held_gen)} ({len(new)} new); '
      f'reps in these genera {sum(1 for g in rows.values() if g in held_gen)}; 217-genomes in these genera {len([a for a in s217 if genus_of.get(a) in held_gen])}')
