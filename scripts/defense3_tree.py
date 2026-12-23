"""A16 T6e: GTPase-domain tree of bacterial IRGs, the short partner, animal IRGs + human GIMAP5, Eleos proteins and dynamin-like
proteins from the 217 IRG genomes; placement description and a parsimony test of 'defense neighbour' on the bacterial-IRG subtree.
Usage: python -I scripts/defense3_tree.py --d data/defense2/chimera --d3 data/defense3"""
import argparse, csv, glob, json, random, subprocess, sys
from collections import Counter, defaultdict
from pathlib import Path
from io import StringIO
import numpy as np
from Bio import Phylo

SEED = 20261223
R = Path('results/defense3'); R.mkdir(parents=True, exist_ok=True)


def read_fasta(p):
    seqs, k = {}, None
    for l in open(p):
        if l.startswith('>'): k = l[1:].split()[0]; seqs[k] = []
        elif k: seqs[k].append(l.strip())
    return {k: ''.join(v).rstrip('*') for k, v in seqs.items()}


def best_gdom(tbl):
    best = {}
    for l in open(tbl):
        if l.startswith('#'): continue
        f = l.split(); g, sc, a, b = f[0], float(f[13]), int(f[19]), int(f[20])
        if g not in best or sc > best[g][0]: best[g] = (sc, a, b, f[3])
    return best


def fitch(tree, states):
    cost = 0
    def rec(cl):
        nonlocal cost
        if cl.is_terminal(): return {states[cl.name]}
        ch = [rec(c) for c in cl.clades]; cnt = Counter(s for S in ch for s in S); mx = max(cnt.values())
        cost += len(ch) - mx
        return {s for s, c in cnt.items() if c == mx}
    rec(tree.root); return cost


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--d', required=True); ap.add_argument('--d3', required=True)
    ap.add_argument('--perms', type=int, default=1000)
    a = ap.parse_args(); D = Path(a.d); D3 = Path(a.d3); W = R / 'tree'; W.mkdir(exist_ok=True)
    loci = list(csv.DictReader(open(D / 'irg_loci.tsv'), delimiter='\t'))
    s1 = {r['gene']: r for r in csv.DictReader(open('results/defense2/loci.tsv'), delimiter='\t')}
    partner = sorted({r['member'] for r in csv.DictReader(open('results/defense2/partner_families.tsv'), delimiter='\t')
                      if r['family_rep'] == 'GCF_900108945.1|NZ_FNYE01000023.1_72'})
    irg = sorted(L['gene'] for L in loci)
    eleos = set()
    for f in glob.glob(str(D / 'df' / '*' / '*defense_finder_genes.tsv')):
        asm = Path(f).parent.name
        for r in csv.DictReader(open(f), delimiter='\t'):
            if r['type'] == 'Eleos': eleos.add(f"{asm}|{r['hit_id']}")
    gd = best_gdom(D3 / 'hmm_gtp.domtbl')
    dyn = set()
    for l in open(D3 / 'hmm_gtp.domtbl'):
        if not l.startswith('#') and l.split()[3] == 'Dynamin_N': dyn.add(l.split()[0])
    dlp = sorted(dyn - eleos - set(irg) - set(partner))
    note = ''
    if len(dlp) > 100:
        note = f'{len(dlp)} dynamin-like proteins found; 100 drawn at random (seed {SEED}) to keep the tree readable'
        dlp = sorted(random.Random(SEED).sample(dlp, 100))
    want = {**{g: 'IRG' for g in irg}, **{g: 'PARTNER' for g in partner}, **{g: 'ELEOS' for g in sorted(eleos)}, **{g: 'DLP' for g in dlp}}
    seqs = {}
    for asm in sorted({g.split('|')[0] for g in want}):
        p = read_fasta(D / 'prot' / f'{asm}.faa')
        for g in want:
            if g.split('|')[0] == asm: seqs[g] = p[g.split('|', 1)[1]]
    animal = read_fasta(D3 / 'animal_refs.faa')
    # animal G domains: hmmsearch with the same GTPase profile set
    open(W / 'animal.faa', 'w').write(''.join(f'>{k}\n{v}\n' for k, v in animal.items()))
    subprocess.run(['hmmsearch', '--cut_ga', '--noali', '-o', '/dev/null', '--domtblout', str(W / 'animal.domtbl'),
                    str(D3 / 'pfam_sel' / 'gtp.hmm'), str(W / 'animal.faa')], check=True)
    gda = best_gdom(W / 'animal.domtbl')
    rows, crop = [], {}
    for g, s in list(seqs.items()) + list(animal.items()):
        b = gd.get(g) or gda.get(g)
        if not b: rows.append((g, 'no GTPase domain')); continue
        crop[g] = s[b[1] - 1:b[2]]
    lab = {**want, **{k: 'ANIMAL' for k in animal}}
    with open(W / 'gdom.faa', 'w') as fh:
        for g, s in crop.items(): fh.write(f'>{g}\n{s}\n')
    aln = subprocess.run(['mafft', '--auto', '--quiet', '--thread', '8', str(W / 'gdom.faa')], capture_output=True, text=True, check=True).stdout
    open(W / 'gdom.aln', 'w').write(aln)
    tr = subprocess.run(['FastTree', '-lg', '-gamma', '-quiet', str(W / 'gdom.aln')], capture_output=True, text=True, check=True).stdout
    open(W / 'gdom.nwk', 'w').write(tr)
    tree = Phylo.read(StringIO(tr), 'newick')
    gim = [t for t in tree.get_terminals() if t.name.startswith('ANIMAL|GIMAP5')]
    tree.root_with_outgroup(gim[0])
    def clade_of(names):
        ca = tree.common_ancestor([t for t in tree.get_terminals() if t.name in names])
        return Counter(lab[t.name] for t in ca.get_terminals()), ca
    animal_irg = [k for k in animal if 'GIMAP' not in k]
    c_an, ca_an = clade_of(set(animal_irg))
    c_birg, ca_birg = clade_of(set(g for g in irg if g in crop))
    c_both, _ = clade_of(set(animal_irg) | set(g for g in irg if g in crop))
    # sister of animal-IRG clade
    path = tree.get_path(ca_an); parent = path[-2] if len(path) >= 2 else tree.root
    sis = Counter(lab[t.name] for c in parent.clades if c is not ca_an for t in c.get_terminals())
    out = dict(n_tips=len(crop), dropped_no_domain=rows, dlp_note=note, n_by_label=dict(Counter(lab[g] for g in crop)),
               domains_used=dict(Counter((gd.get(g) or gda.get(g))[3] for g in crop)),
               smallest_clade_with_all_animal_IRGs=dict(c_an), sister_of_animal_IRG_clade=dict(sis),
               smallest_clade_with_all_bacterial_IRGs=dict(c_birg), smallest_clade_with_animal_and_bacterial_IRGs=dict(c_both))
    # parsimony test on bacterial-IRG subtree
    sub = Phylo.read(StringIO(tr), 'newick'); sub.root_with_outgroup([t for t in sub.get_terminals() if t.name.startswith('ANIMAL|GIMAP5')][0])
    keep = set(g for g in irg if g in crop)
    for t in list(sub.get_terminals()):
        if t.name not in keep: sub.prune(t)
    st = {g: s1[g]['irg_def'] == 'True' for g in keep}
    typ = {g: s1[g]['type'] for g in keep}
    obs = fitch(sub, st); rng = random.Random(SEED); names = sorted(keep); vals = [st[n] for n in names]; le = 0; null = []
    for _ in range(a.perms):
        v = vals[:]; rng.shuffle(v); c = fitch(sub, dict(zip(names, v))); null.append(c); le += c <= obs
    p = (1 + le) / (a.perms + 1)
    obs_t = fitch(sub, typ)
    out['parsimony_defense'] = dict(tips=len(keep), with_def=sum(vals), observed_steps=obs, null_median=float(np.median(null)),
                                    null_q05=float(np.percentile(null, 5)), p=round(p, 4), verdict='CLADE-ASSOCIATED' if p < 0.05 else 'NOT CLADE-ASSOCIATED')
    out['asp_glu_steps'] = dict(observed=obs_t, n_D=sum(1 for g in keep if typ[g] == 'D'), n_E=sum(1 for g in keep if typ[g] == 'E'))
    json.dump(out, open(R / 'tree_readout.json', 'w'), indent=1, default=str)
    print(json.dumps(out, indent=1, default=str))


if __name__ == '__main__':
    main()
