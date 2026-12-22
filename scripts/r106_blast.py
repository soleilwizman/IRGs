#!/usr/bin/env python
"""A11 step 2: NCBI BLAST (URL API) of the family representatives (families covering >= 90% of controls)
against pdb and swissprot. Writes data/r106/blast_{pdb,swissprot}.xml."""
import csv, re, sys, time, urllib.parse, urllib.request
from pathlib import Path
O = Path('data/r106'); U = 'https://blast.ncbi.nlm.nih.gov/Blast.cgi'
fams = list(csv.DictReader(open(O / 'families.tsv'), delimiter='\t'))
take = []
for f in fams:
    take.append(f)
    if float(f['cum_frac']) >= 0.9: break
seqs, n = {}, None
for l in open(O / 'controls.faa'):
    if l.startswith('>'): n = l[1:].strip(); seqs[n] = ''
    else: seqs[n] += l.strip()
query = ''.join(f">{f['family']}\n{seqs[f['rep']]}\n" for f in take)
def call(params):
    data = urllib.parse.urlencode(params).encode()
    return urllib.request.urlopen(urllib.request.Request(U, data=data), timeout=120).read().decode()
rids = {}
for db in ('pdb', 'swissprot'):
    r = call({'CMD': 'Put', 'PROGRAM': 'blastp', 'DATABASE': db, 'QUERY': query, 'EXPECT': '1e-10', 'HITLIST_SIZE': '25',
              'tool': 'irg-evo2-r106'})
    rid = re.search(r'RID = (\S+)', r).group(1); rids[db] = rid; print(db, 'RID', rid, flush=True); time.sleep(15)
pending = set(rids)
while pending:
    time.sleep(65)
    for db in list(pending):
        s = call({'CMD': 'Get', 'FORMAT_OBJECT': 'SearchInfo', 'RID': rids[db], 'tool': 'irg-evo2-r106'})
        st = re.search(r'Status=(\w+)', s).group(1); print(db, st, flush=True)
        if st == 'READY':
            x = call({'CMD': 'Get', 'FORMAT_TYPE': 'XML', 'RID': rids[db], 'tool': 'irg-evo2-r106'})
            (O / f'blast_{db}.xml').write_text(x); pending.discard(db)
        elif st in ('FAILED', 'UNKNOWN'):
            sys.exit(f'{db} {st}')
        time.sleep(11)
print('done', [f['family'] for f in take])
