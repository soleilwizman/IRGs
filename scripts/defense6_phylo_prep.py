"""A18 P: sequence set for the phylogeny, cropped to the best GTPase domain (A16 GTPase profiles, --cut_ga).
Writes data/defense6/{gdom.faa, labels.tsv, prep_log.json}."""
import csv, glob, json, random, subprocess, tempfile
from collections import Counter
from pathlib import Path
# P-loop GTPase (G) domain profiles only; the A16 set also holds GAPs, effector and accessory domains (KH, TrmE_N, ...)
GDOM = {'AIG1', 'Arf', 'DO-GTPase1', 'DO-GTPase2', 'Dynamin_N', 'FeoB_N', 'GBP', 'GTP_EFTU', 'Gtr1_RagA', 'IIGP', 'MeaB', 'MMR_HSR1',
        'Ras', 'RHD3_GTPase', 'Roc', 'RsgA_GTPase', 'Septin', 'SRP54', 'URGCP_GTPase'}
SEED = 20261223; O = Path('data/defense6'); U = O / 'uniprot'; D2 = Path('data/defense2/chimera'); D3 = Path('data/defense3')


def rf(p):
    s, k = {}, None
    for l in open(p):
        if l.startswith('>'): k = l[1:].split()[0]; s[k] = []
        elif k: s[k].append(l.strip())
    return {k: ''.join(v).rstrip('*') for k, v in s.items()}


def cluster_reps(seqs, cap, tag):
    with tempfile.TemporaryDirectory() as td:
        f = Path(td) / 'in.faa'; f.write_text(''.join(f'>{k}\n{v}\n' for k, v in seqs.items()))
        subprocess.run(['mmseqs', 'easy-cluster', str(f), f'{td}/c', f'{td}/tmp', '--min-seq-id', '0.5', '-c', '0.8',
                        '--cov-mode', '0', '-v', '1', '--threads', '8'], check=True, capture_output=True)
        reps = sorted({l.split('\t')[0] for l in open(f'{td}/c_cluster.tsv')})
    n = len(reps)
    if len(reps) > cap: reps = sorted(random.Random(f'{SEED}:{tag}').sample(reps, cap))
    return {r: seqs[r] for r in reps}, n


def main():
    log = {}; seqs, lab = {}, {}
    def add(d, l):
        for k, v in d.items(): seqs[k] = v; lab[k] = l
    s = rf('data/full_sets/sets.faa')
    birg = {k.replace('RS_', '').replace('GB_', '').rsplit('|', 1)[0]: v for k, v in s.items() if k.endswith('|IRG')}
    add(birg, 'BIRG')
    part = sorted({r['member'] for r in csv.DictReader(open('results/defense2/partner_families.tsv'), delimiter='\t')
                   if r['family_rep'] == 'GCF_900108945.1|NZ_FNYE01000023.1_72'})
    cache = {}
    def prot(g):
        a = g.split('|')[0]
        if a not in cache: cache[a] = rf(D2 / 'prot' / f'{a}.faa')
        return cache[a][g.split('|', 1)[1]]
    add({g: prot(g) for g in part}, 'PARTNER')
    eleos = set()
    for f in glob.glob(str(D2 / 'df' / '*' / '*defense_finder_genes.tsv')):
        a = Path(f).parent.name
        for r in csv.DictReader(open(f), delimiter='\t'):
            if r['type'] == 'Eleos': eleos.add(f"{a}|{r['hit_id']}")
    add({g: prot(g) for g in sorted(eleos)}, 'ELEOS')
    dyn = sorted({l.split()[0] for l in open(D3 / 'hmm_gtp.domtbl') if not l.startswith('#') and l.split()[3] == 'Dynamin_N'} - eleos - set(lab))
    dl = sorted(random.Random(f'{SEED}:dlp').sample(dyn, 30)); add({g: prot(g) for g in dl}, 'BDLP')
    for name, labl, cap in (('euk_irg', 'EUK_IRG', 80), ('aig1', 'AIG1', 20), ('gbp', 'GBP', 20), ('dynamin', 'DYNAMIN', 20),
                            ('septin', 'SEPTIN', 20), ('eftu', 'EFTU', 20), ('mmrhsr1', 'MMR_HSR1', 20)):
        u = {k.split('|')[1] if '|' in k else k: v for k, v in rf(U / f'{name}.faa').items()}
        u = {f'{labl}|{k}': v for k, v in u.items() if k not in lab}
        reps, n = cluster_reps(u, cap, name); add(reps, labl); log[name] = dict(entries=len(u), clusters50=n, kept=len(reps))
    # crop to best GTPase domain
    with tempfile.TemporaryDirectory() as td:
        f = Path(td) / 'all.faa'; f.write_text(''.join(f'>{k}\n{v}\n' for k, v in seqs.items()))
        subprocess.run(['hmmsearch', '--cut_ga', '--noali', '-o', '/dev/null', '--domtblout', f'{td}/d.tbl', str(D3 / 'pfam_sel' / 'gtp.hmm'), str(f)], check=True)
        best = {}
        for l in open(f'{td}/d.tbl'):
            if l.startswith('#'): continue
            x = l.split(); g, sc = x[0], float(x[13])
            if x[3] not in GDOM: continue
            if g not in best or sc > best[g][0]: best[g] = (sc, int(x[19]), int(x[20]), x[3])
    miss = Counter(lab[g] for g in seqs if g not in best)
    with open(O / 'gdom.faa', 'w') as fh, open(O / 'labels.tsv', 'w') as lt:
        lt.write('id\tlabel\tdomain\tfrom\tto\tlength\tsource_id\n')
        for i, g in enumerate(sorted(seqs, key=lambda k: (lab[k], k))):
            if g not in best: continue
            sc, a, b, dn = best[g]; sid = f's{i:04d}'
            fh.write(f'>{sid}\n{seqs[g][a - 1:b]}\n'); lt.write(f'{sid}\t{lab[g]}\t{dn}\t{a}\t{b}\t{len(seqs[g])}\t{g}\n')
    log['n_by_label'] = dict(Counter(lab[g] for g in seqs if g in best)); log['no_gtpase_domain'] = dict(miss)
    json.dump(log, open(O / 'prep_log.json', 'w'), indent=1); print(json.dumps(log, indent=1))


if __name__ == '__main__':
    main()
