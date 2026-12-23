"""A18 P descriptive detail: strays, bacterial IRGs inside the eukaryotic group, and the closest bacterial group (walking up)."""
import sys, csv; sys.path.insert(0, 'scripts')
import defense6_tree_analyze as a
from collections import Counter
s1 = {r['gene']: r for r in csv.DictReader(open('results/defense2/loci.tsv'), delimiter='\t')}
meta = {r['prot'].replace('RS_', '').replace('GB_', ''): (r['genus'], r['phylum'], r['length']) for r in csv.DictReader(open('data/full_sets/irg.tsv'), delimiter='\t')}
def m(n): return meta.get(a.lab[n]['source_id'], ('?', '?', '?'))
def desc(n):
    l = a.lab[n]; sid = l['source_id']
    if a.L[n] in a.BAC:
        g = m(n); return f"{a.L[n]} {sid} {g[0]} ({g[1]}) type={s1.get(sid, {}).get('type', '?')} defense={s1.get(sid, {}).get('irg_def', 'held-out')}"
    return f"{a.L[n]} {sid} len={l['length']}"
for name, path in (('ML tree (trimmed alignment, IQ-TREE)', a.IQ / 'main.treefile'), ('FastTree (untrimmed alignment)', a.IQ / 'fasttree_untrimmed.tre')):
    t, _ = a.rooted(path)
    euk = {k for k in a.L if a.L[k] == 'EUK_IRG'}; bac = {k for k in a.L if a.L[k] in a.BAC}
    E, ein, eout = a.core_clade(t, euk); B, bin_, bout = a.core_clade(t, bac)
    print(f'== {name}')
    print(f'eukaryotic IRGs inside the bacterial-IRG group: {len(euk & bin_)} of {len(euk)}')
    out_ = sorted(euk - bin_)
    print('eukaryotic IRGs outside it:', [desc(n) for n in out_] if len(out_) <= 6 else f'{len(out_)} (all but {len(euk) - len(out_)})')
    print('non-IRG proteins inside it:', [desc(n) for n in sorted(bin_) if a.L[n] not in ('BIRG', 'EUK_IRG', 'PARTNER')])
    print('bacterial IRGs inside the eukaryotic group:', [desc(n) for n in sorted(ein) if a.L[n] in a.BAC])
    path_ = t.get_path(E); nodes = [t.root] + path_
    for i in range(len(nodes) - 1, 0, -1):
        child, par = nodes[i], nodes[i - 1]
        sis = [x.name for c in par.clades if c is not child for x in c.get_terminals()]
        comp = Counter(a.L[n] for n in sis)
        sup = a.support(par) if 'IQ-TREE' in name else par.confidence
        print(f'  up {len(nodes) - i}: sister {dict(comp)}; support of the joining node {sup}')
        if comp.get('BIRG', 0) > 0:
            b = [n for n in sis if a.L[n] == 'BIRG']
            print('    closest bacterial group:', dict(Counter(m(n)[1] for n in b)), dict(Counter(m(n)[0] for n in b).most_common(8)),
                  'defense', dict(Counter(s1.get(a.lab[n]['source_id'], {}).get('irg_def', 'held-out') for n in b)),
                  'type', dict(Counter(s1.get(a.lab[n]['source_id'], {}).get('type', '?') for n in b)))
            break
