"""Merge full-run shard outputs into one results folder.

Concatenates variant_scores.tsv (header once), copies fastpass.npz from the
shard that ran FASTPASS=all, sums GPU-hours from run_meta.json, and checks that
every variant in the panel was scored exactly once.
"""
import argparse, json, shutil
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument('--shards', nargs='+', required=True)
ap.add_argument('--out', required=True)
ap.add_argument('--panel', required=True, help='variants.jsonl of the whole panel')
a = ap.parse_args()

out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
header, rows, metas = None, [], []
for s in map(Path, a.shards):
    lines = (s / 'variant_scores.tsv').read_text().splitlines()
    if header is None:
        header = lines[0]
    assert lines[0] == header, f'header mismatch in {s}'
    rows += lines[1:]
    metas.append(json.loads((s / 'run_meta.json').read_text()))
    if (s / 'fastpass.npz').exists():
        shutil.copy(s / 'fastpass.npz', out / 'fastpass.npz')
assert (out / 'fastpass.npz').exists(), 'no shard has fastpass.npz'

cols = header.split('\t'); K = [cols.index(c) for c in ('name', 'res_idx', 'alt_codon')]
ids = [tuple(r.split('\t')[k] for k in K) for r in rows]
panel_ids = [(v['name'], str(v['res_idx']), v['alt_codon']) for v in map(json.loads, open(a.panel))]
dup = len(ids) - len(set(ids))
missing = set(panel_ids) - set(ids)
extra = set(ids) - set(panel_ids)
print(f'rows {len(rows)}  panel {len(panel_ids)}  duplicates {dup}  missing {len(missing)}  extra {len(extra)}')
assert dup == 0 and not missing and not extra, 'shard merge does not match the panel'

(out / 'variant_scores.tsv').write_text(header + '\n' + '\n'.join(rows) + '\n')
gpu_h = sum(m['total_seconds'] for m in metas) / 3600
json.dump({'shards': [str(s) for s in a.shards], 'gpu_hours_total': gpu_h, 'per_shard': [{k: v for k, v in m.items() if k != 'ref_scores'} for m in metas]},
          open(out / 'run_meta.json', 'w'), indent=1)
print(f'GPU-h total {gpu_h:.2f}')
