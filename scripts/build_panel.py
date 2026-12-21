#!/usr/bin/env python
"""Experiment 1 panel: key codons + 30 random codons per gene, 19 missense + 1 silent + 1 stop each.

Codon choice: the genome's most common codon for each amino acid (from all its CDS);
the second most common is stored too for the codon-choice sanity check.
Key codons: IRGs by MAFFT alignment to Irga6 (positions in IRGA6_KEYS); housekeeping
GTPases by motif (first residue G, K and S/T of each GxxxxGK[ST]; D and G of the next DxxG).
"""
import argparse, csv, json, random, re
from collections import Counter, defaultdict
from pathlib import Path
from Bio import SeqIO, AlignIO
from Bio.Data.CodonTable import unambiguous_dna_by_id

T11 = unambiguous_dna_by_id[11]
FWD = dict(T11.forward_table)
STOPS = list(T11.stop_codons)
AAS = sorted(set(FWD.values()))
IRGA6_KEYS = {76: 'Ploop_G1', 79: 'Ploop_G4', 81: 'Ploop_G6', 82: 'Ploop_K', 83: 'Ploop_S',
              102: 'switchI_T', 106: 'res106', 126: 'G3_D', 129: 'G3_G', 159: 'res159'}
SEED = 20261221
N_RANDOM = 30


def codon_usage(cds_fna):
    c = Counter()
    for r in SeqIO.parse(cds_fna, 'fasta'):
        if 'pseudo=true' in r.description or 'partial=' in r.description:
            continue
        s = str(r.seq).upper()
        if len(s) % 3:
            continue
        c.update(s[i:i + 3] for i in range(0, len(s), 3))
    by_aa = defaultdict(list)
    for cod, n in c.items():
        if cod in FWD:
            by_aa[FWD[cod]].append((n, cod))
        elif cod in STOPS:
            by_aa['*'].append((n, cod))
    return {aa: [cod for n, cod in sorted(v, reverse=True)] for aa, v in by_aa.items()}


def irg_keys(aln_path):
    """protein_id -> {residue index (0-based): (label, irga6_pos)}"""
    aln = AlignIO.read(aln_path, 'fasta')
    ref = next(r for r in aln if r.id.startswith('Irga6'))
    col, n = {}, 0
    for i, ch in enumerate(str(ref.seq)):
        if ch != '-':
            n += 1; col[n] = i
    out = {}
    for r in aln:
        if r.id.startswith('Irga6'):
            continue
        s = str(r.seq); idx = {}; k = -1
        for i, ch in enumerate(s):
            if ch != '-':
                k += 1; idx[i] = k
        out[r.id] = {idx[col[p]]: (lab, p) for p, lab in IRGA6_KEYS.items() if col[p] in idx}
    return out


def motif_keys(prot):
    keys = {}
    for d, m in enumerate(re.finditer(r'(?=(G....GK[ST]))', prot)):
        s = m.start(); dom = f'GD{d + 1}'
        keys[s] = (f'{dom}_Ploop_G1', None); keys[s + 6] = (f'{dom}_Ploop_K', None)
        keys[s + 7] = (f'{dom}_Ploop_ST', None)
        g3 = re.search(r'D..G', prot[s + 40:s + 110])
        if g3:
            keys[s + 40 + g3.start()] = (f'{dom}_G3_D', None); keys[s + 40 + g3.start() + 3] = (f'{dom}_G3_G', None)
    return keys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--windows', required=True)
    ap.add_argument('--datasets', required=True)
    ap.add_argument('--aln', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    W = Path(a.windows); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    roots = [Path(p) for p in a.datasets.split(',')]
    genes = list(csv.DictReader(open(W / 'genes.tsv'), delimiter='\t'))
    cds = {r.id: str(r.seq) for r in SeqIO.parse(W / 'cds.fa', 'fasta')}
    prot = {r.id: str(r.seq) for r in SeqIO.parse(W / 'prot.fa', 'fasta')}
    ik = irg_keys(a.aln)
    usage_cache, key_rows, n_var = {}, [], 0
    with open(out / 'variants.jsonl', 'w') as fh:
        for g in genes:
            name = g['name']; acc = g['assembly']
            if acc not in usage_cache:
                d = next(r / acc for r in roots if (r / acc).is_dir())
                usage_cache[acc] = codon_usage(d / 'cds_from_genomic.fna')
            use = usage_cache[acc]
            c, p = cds[name], prot[name]
            L = len(p)
            keys = ik[g['protein_id']] if g['role'] == 'IRG' else motif_keys(p)
            keys = {i: v for i, v in keys.items() if 0 < i < L}
            rng = random.Random(f'{SEED}|{name}')
            pool = [i for i in range(1, L) if i not in keys]
            rand = sorted(rng.sample(pool, N_RANDOM))
            panel = [(i, keys[i][0], keys[i][1]) for i in sorted(keys)] + [(i, 'random', None) for i in rand]
            for i, lab, ipos in panel:
                ref = c[3 * i:3 * i + 3]; raa = FWD.get(ref)
                assert raa == p[i] or i == 0, (name, i, ref, raa, p[i])
                key_rows.append(dict(name=name, role=g['role'], genus=g['genus'], res_idx=i,
                                     res_aa=raa, label=lab, irga6_pos=ipos or ''))
                alts = []
                for aa in AAS:
                    if aa != raa:
                        alts.append(('missense', aa, use[aa][0], use[aa][1] if len(use[aa]) > 1 else use[aa][0]))
                syn = [x for x in use[raa] if x != ref]
                if syn:
                    alts.append(('silent', raa, syn[0], syn[1] if len(syn) > 1 else syn[0]))
                alts.append(('stop', '*', use['*'][0], use['*'][1]))
                for cls, aa, cod1, cod2 in alts:
                    fh.write(json.dumps(dict(name=name, res_idx=i, label=lab, irga6_pos=ipos,
                                             ref_codon=ref, ref_aa=raa, alt_aa=aa, cls=cls,
                                             alt_codon=cod1, alt_codon2=cod2,
                                             win_pos=int(g['short_cds_off']) + 3 * i)) + '\n')
                    n_var += 1
    with open(out / 'panel_codons.tsv', 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=list(key_rows[0]), delimiter='\t'); w.writeheader(); w.writerows(key_rows)
    json.dump({acc: {aa: v for aa, v in u.items()} for acc, u in usage_cache.items()},
              open(out / 'codon_usage_ranked.json', 'w'), indent=0)
    print(f'{len(genes)} genes, {len(key_rows)} panel codons, {n_var} variants')
    for g in genes:
        ks = [r for r in key_rows if r['name'] == g['name'] and r['label'] != 'random']
        print(g['name'], ' '.join(f"{r['label']}={r['res_aa']}{r['res_idx'] + 1}" for r in ks))


if __name__ == '__main__':
    main()
