#!/usr/bin/env python
"""Slim-design panel for the full run (predictions file amendment A3).

IRG: 10 key codons (L-INS-i alignment with Irga6) + 10 random codons, all changes.
CTRL: the codon aligned with Irga6 106 (MAFFT --auto alignment of IRGs, controls and Irga6), all changes.
Housekeeping: 30 genes (at most one per genus, seed 20261221): motif key codons + 30 random codons.
Every codon gets 19 missense + 1 silent (if any) + 1 stop, genome's most common codons.
"""
import argparse, csv, json, random
from collections import defaultdict
from pathlib import Path
from Bio import SeqIO

import sys
sys.path.insert(0, str(Path(__file__).parent))
from build_panel import codon_usage, irg_keys, motif_keys, FWD, AAS, SEED  # noqa: E402


def variants_for(i, lab, ipos, c, raa, use, g, name):
    ref = c[3 * i:3 * i + 3]
    out = []
    for aa in AAS:
        if aa != raa:
            out.append(('missense', aa, use[aa][0], use[aa][1] if len(use[aa]) > 1 else use[aa][0]))
    syn = [x for x in use[raa] if x != ref]
    if syn:
        out.append(('silent', raa, syn[0], syn[1] if len(syn) > 1 else syn[0]))
    out.append(('stop', '*', use['*'][0], use['*'][1]))
    return [dict(name=name, res_idx=i, label=lab, irga6_pos=ipos, ref_codon=ref, ref_aa=raa, alt_aa=aa,
                 cls=cls, alt_codon=c1, alt_codon2=c2, win_pos=int(g['short_cds_off']) + 3 * i)
            for cls, aa, c1, c2 in out]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--windows', required=True)
    ap.add_argument('--aln-irg', required=True, help='L-INS-i alignment, ids = protein_id, includes Irga6')
    ap.add_argument('--aln-all', required=True, help='--auto alignment of IRGs + controls + Irga6')
    ap.add_argument('--usage', required=True, help='JSON: assembly -> ranked codons per amino acid')
    ap.add_argument('--out', required=True)
    ap.add_argument('--n-random-irg', type=int, default=10)
    ap.add_argument('--n-hk', type=int, default=30)
    a = ap.parse_args()
    W = Path(a.windows); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    genes = list(csv.DictReader(open(W / 'genes.tsv'), delimiter='\t'))
    cds = {r.id: str(r.seq) for r in SeqIO.parse(W / 'cds.fa', 'fasta')}
    prot = {r.id: str(r.seq) for r in SeqIO.parse(W / 'prot.fa', 'fasta')}
    usage = json.load(open(a.usage))
    ki = irg_keys(a.aln_irg); ka = irg_keys(a.aln_all)
    rng = random.Random(SEED)
    hk = [g for g in genes if g['role'] in ('Era', 'Der', 'EngB')]
    by_genus = defaultdict(list)
    for g in sorted(hk, key=lambda g: g['name']):
        by_genus[g['genus']].append(g)
    genera = sorted(by_genus); rng.shuffle(genera)
    hk_pick = {rng.choice(by_genus[gen])['name'] for gen in genera[:a.n_hk]}
    rows, nvar, skipped = [], 0, []
    with open(out / 'variants.jsonl', 'w') as fh:
        for g in genes:
            name, role, pid = g['name'], g['role'], g['protein_id']
            c, p = cds[name], prot[name]; L = len(p)
            use = usage[g['assembly']]
            grng = random.Random(f'{SEED}|{name}')
            if role == 'IRG':
                keys = {i: v for i, v in ki.get(pid, {}).items() if 0 < i < L}
                pool = [i for i in range(1, L) if i not in keys]
                panel = [(i, keys[i][0], keys[i][1]) for i in sorted(keys)] + \
                        [(i, 'random', None) for i in sorted(grng.sample(pool, a.n_random_irg))]
            elif role == 'CTRL':
                k = {i: v for i, v in ka.get(pid, {}).items() if v[0] == 'res106' and 0 < i < L}
                if not k:
                    skipped.append((name, 'gap at Irga6 106')); continue
                panel = [(i, 'res106', 106) for i in k]
            elif name in hk_pick:
                keys = {i: v for i, v in motif_keys(p).items() if 0 < i < L}
                pool = [i for i in range(1, L) if i not in keys]
                panel = [(i, keys[i][0], None) for i in sorted(keys)] + \
                        [(i, 'random', None) for i in sorted(grng.sample(pool, 30))]
            else:
                continue
            for i, lab, ipos in panel:
                raa = FWD.get(c[3 * i:3 * i + 3])
                rows.append(dict(name=name, role=role, genus=g['genus'], res_idx=i, res_aa=raa, label=lab,
                                 irga6_pos=ipos or ''))
                for v in variants_for(i, lab, ipos, c, raa, use, g, name):
                    fh.write(json.dumps(v) + '\n'); nvar += 1
    with open(out / 'panel_codons.tsv', 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
    (out / 'skipped.tsv').write_text('name\treason\n' + ''.join(f'{n}\t{r}\n' for n, r in skipped))
    from collections import Counter
    print(f'{len(rows)} panel codons, {nvar} variants; by role',
          dict(Counter(r['role'] for r in rows)), f'; housekeeping genes in panel {len(hk_pick)}; skipped {len(skipped)}')
    gpu_h = (nvar * 2 + len(genes) * 2) * 8192 / 26000 / 3600
    print(f'estimated GPU-h at 26k nt/s: {gpu_h:.1f}')


if __name__ == '__main__':
    main()
