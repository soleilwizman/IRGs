#!/usr/bin/env python
"""A10a: fetch NCBI Datasets genome reports (BioSample attributes, type material) for the host genomes.
Writes data/hosts/ncbi_reports.jsonl (one report per accession, as returned)."""
import json, sys, time, urllib.request
from pathlib import Path
accs = [l.strip() for l in open('data/hosts/accessions.txt') if l.strip()]
out = Path('data/hosts/ncbi_reports.jsonl'); got = {}
for i in range(0, len(accs), 40):
    chunk = accs[i:i + 40]
    url = f'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{",".join(chunk)}/dataset_report?page_size=100'
    req = urllib.request.Request(url, headers={'User-Agent': 'irg-evo2-hosts', 'Accept': 'application/json'})
    for attempt in range(4):
        try:
            d = json.load(urllib.request.urlopen(req, timeout=60)); break
        except Exception as e:
            print('retry', i, e, file=sys.stderr); time.sleep(3 * (attempt + 1))
    else:
        sys.exit(f'failed chunk {i}')
    for r in d.get('reports', []):
        got[r['accession']] = r
        pa = r.get('paired_accession')
        if pa: got.setdefault(pa, r)
    time.sleep(0.5)
with open(out, 'w') as f:
    for a in accs:
        if a in got: f.write(json.dumps({'query': a, 'report': got[a]}) + '\n')
print(f'{sum(a in got for a in accs)} / {len(accs)} reports', [a for a in accs if a not in got][:10])
