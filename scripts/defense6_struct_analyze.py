"""A18 S readout: TM-align of each bacterial IRG (and partner, Eleos protein) against the 15 references; TM normalised by the
bacterial protein. Usage: python -I scripts/defense6_struct_analyze.py --pdb data/defense6/fold/pdb --plddt data/defense6/fold/plddt.tsv"""
import argparse, csv, json, re, subprocess
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
R = Path('results/defense6'); R.mkdir(parents=True, exist_ok=True)
ANIMAL_IRG = ['Irga6_mouse', 'Irgb6_mouse', 'Irgm1_mouse', 'IRGM_human', 'IRGC_human']
FAMILY = {**{k: 'animal IRG' for k in ANIMAL_IRG}, 'GIMAP5_human': 'GIMAP', 'GBP1_human': 'GBP', 'atlastin1_human': 'GBP/atlastin',
          'MxA_human': 'dynamin/Mx', 'dynamin1_human': 'dynamin/Mx', 'DynA_bsub': 'bacterial dynamin', 'septin2_human': 'septin',
          'Era_ecoli': 'Era/Der (TRAFAC)', 'Der_ecoli': 'Era/Der (TRAFAC)', 'EFTu_ecoli': 'EF-Tu'}


def tm(a, b):
    o = subprocess.run(['TMalign', str(a), str(b)], capture_output=True, text=True).stdout
    x = re.findall(r'TM-score= ([\d.]+) \((?:if )?normalized by length of (?:Chain|Structure)_1', o)
    return float(x[0]) if x else float('nan')


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--pdb', required=True); ap.add_argument('--plddt', required=True); a = ap.parse_args()
    P = Path(a.pdb)
    pl = {}
    for r in csv.reader(open(a.plddt), delimiter='\t'): pl[r[0]] = dict(len=int(r[1]), plddt=float(r[2]), ptm=float(r[3]))
    f = lambda k: P / (k.replace('|', '__') + '.pdb')
    refs = sorted(k[4:] for k in pl if k.startswith('REF|'))
    q = sorted(k for k in pl if not k.startswith('REF|'))
    jobs = [(k, r) for k in q for r in refs]
    with ThreadPoolExecutor(8) as ex: res = list(ex.map(lambda kr: tm(f(kr[0]), f('REF|' + kr[1])), jobs))
    T = defaultdict(dict)
    for (k, r), s in zip(jobs, res): T[k][r] = s
    with open(R / 'tm_scores.tsv', 'w') as fh:
        fh.write('protein\tlength\tplddt\t' + '\t'.join(refs) + '\n')
        for k in q: fh.write(f"{k}\t{pl[k]['len']}\t{pl[k]['plddt']:.1f}\t" + '\t'.join(f'{T[k][r]:.3f}' for r in refs) + '\n')
    birg = [k for k in q if k.startswith('BIRG|')]
    inc = [k for k in birg if pl[k]['plddt'] >= 60]
    best = {k: max(refs, key=lambda r: T[k][r]) for k in q}
    frac = sum(best[k] in ANIMAL_IRG for k in inc) / len(inc) if inc else float('nan')
    med = float(np.median([max(T[k][r] for r in ANIMAL_IRG) for k in inc])) if inc else float('nan')
    v = 'STRUCTURALLY IRG' if frac >= 0.8 and med >= 0.5 else ('NOT IRG-SPECIFIC' if frac < 0.5 else 'MIXED')
    out = dict(n_birg=len(birg), included=len(inc), left_out_low_plddt=len(birg) - len(inc),
               plddt_median_birg=float(np.median([pl[k]['plddt'] for k in birg])), frac_best_animal_irg=round(frac, 3),
               median_best_animal_irg_tm=round(med, 3), verdict=v,
               best_ref_counts_included=dict(Counter(best[k] for k in inc)),
               best_family_counts_included=dict(Counter(FAMILY[best[k]] for k in inc)),
               median_tm_by_ref_included={r: round(float(np.median([T[k][r] for k in inc])), 3) for r in refs})
    # second-best margin: how far ahead is the animal-IRG match over the best non-IRG reference
    out['median_margin_animal_irg_minus_best_other'] = round(float(np.median([max(T[k][r] for r in ANIMAL_IRG) - max(T[k][r] for r in refs if r not in ANIMAL_IRG) for k in inc])), 3)
    # partners: best reference, and TM against own IRG (same assembly and contig, nearest gene number)
    part = [k for k in q if k.startswith('PARTNER|')]
    def loc(k):
        _, asm, pid = k.split('|'); c, n = pid.rsplit('_', 1); return asm, c, int(n)
    birg_loc = defaultdict(list)
    for k in birg:
        try: asm, c, n = loc(k); birg_loc[(asm, c)].append((n, k))
        except ValueError: pass
    pp = []
    for k in part:
        asm, c, n = loc(k); cand = birg_loc.get((asm, c), [])
        own = min(cand, key=lambda x: abs(x[0] - n))[1] if cand else None
        pp.append(dict(partner=k, len=pl[k]['len'], plddt=pl[k]['plddt'], best_ref=best[k], best_tm=T[k][best[k]],
                       own_irg=own, tm_vs_own_irg=tm(f(k), f(own)) if own else None))
    out['partners'] = dict(n=len(part), best_family=dict(Counter(FAMILY[x['best_ref']] for x in pp)),
                           median_plddt=float(np.median([x['plddt'] for x in pp])),
                           median_tm_vs_own_irg=float(np.median([x['tm_vs_own_irg'] for x in pp if x['tm_vs_own_irg'] is not None])),
                           with_own_irg=sum(x['own_irg'] is not None for x in pp))
    json.dump(pp, open(R / 'partners_struct.json', 'w'), indent=1)
    el = [k for k in q if k.startswith('ELEOS|')]
    out['eleos'] = dict(n=len(el), best_family=dict(Counter(FAMILY[best[k]] for k in el)))
    # defense-linked vs rest (descriptive)
    s1 = {r['gene']: r['irg_def'] == 'True' for r in csv.DictReader(open('results/defense2/loci.tsv'), delimiter='\t')}
    grp = defaultdict(list)
    for k in inc:
        g = k[5:]
        if g in s1: grp['defense' if s1[g] else 'no_defense'].append(k)
    out['by_defense'] = {g: dict(n=len(ks), frac_best_animal_irg=round(sum(best[k] in ANIMAL_IRG for k in ks) / len(ks), 3),
                                 median_best_animal_irg_tm=round(float(np.median([max(T[k][r] for r in ANIMAL_IRG) for k in ks])), 3))
                         for g, ks in grp.items() if ks}
    json.dump(out, open(R / 'struct_readout.json', 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
