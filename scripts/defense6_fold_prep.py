"""A18 S: proteins to fold. Writes data/defense6/fold_in.faa (ids: BIRG|asm|pid, PARTNER|..., ELEOS|..., REF|name)."""
import csv, glob
from pathlib import Path
D2 = Path('data/defense2/chimera')


def rf(p):
    s, k = {}, None
    for l in open(p):
        if l.startswith('>'): k = l[1:].split()[0]; s[k] = []
        elif k: s[k].append(l.strip())
    return {k: ''.join(v).rstrip('*') for k, v in s.items()}


out = {}
for k, v in rf('data/full_sets/sets.faa').items():
    if k.endswith('|IRG'): out['BIRG|' + k.replace('RS_', '').replace('GB_', '').rsplit('|', 1)[0]] = v
cache = {}
def prot(g):
    a = g.split('|')[0]
    if a not in cache: cache[a] = rf(D2 / 'prot' / f'{a}.faa')
    return cache[a][g.split('|', 1)[1]]
for g in sorted({r['member'] for r in csv.DictReader(open('results/defense2/partner_families.tsv'), delimiter='\t')
                 if r['family_rep'] == 'GCF_900108945.1|NZ_FNYE01000023.1_72'}):
    out['PARTNER|' + g] = prot(g)
for f in glob.glob(str(D2 / 'df' / '*' / '*defense_finder_genes.tsv')):
    a = Path(f).parent.name
    for r in csv.DictReader(open(f), delimiter='\t'):
        if r['type'] == 'Eleos': out[f"ELEOS|{a}|{r['hit_id']}"] = prot(f"{a}|{r['hit_id']}")
names = {'Q9QZ85': 'Irga6_mouse', 'Q62293': 'Irgb6_mouse', 'Q60766': 'Irgm1_mouse', 'A1A4Y4': 'IRGM_human', 'Q6NXR0': 'IRGC_human',
         'Q96F15': 'GIMAP5_human', 'P32455': 'GBP1_human', 'P20591': 'MxA_human', 'Q05193': 'dynamin1_human', 'Q15019': 'septin2_human',
         'Q8WXF7': 'atlastin1_human', 'P06616': 'Era_ecoli', 'P0A6P5': 'Der_ecoli', 'P0CE47': 'EFTu_ecoli', 'P54159': 'DynA_bsub'}
for f in ('data/defense3/animal_refs.faa', 'data/defense6/refs/refs_new.faa'):
    for k, v in rf(f).items():
        acc = next((p for p in k.split('|') if p in names), None)
        if acc in names: out['REF|' + names[acc]] = v
missing = [n for n in names.values() if 'REF|' + n not in out]
with open('data/defense6/fold_in.faa', 'w') as fh:
    for k, v in sorted(out.items(), key=lambda kv: len(kv[1])): fh.write(f'>{k}\n{v}\n')
from collections import Counter
print(Counter(k.split('|')[0] for k in out), 'missing refs:', missing, 'max len', max(len(v) for v in out.values()), 'total aa', sum(len(v) for v in out.values()))
