#!/usr/bin/env python
"""Build the full-run gene sets from the GTDB search (predictions file amendments A1, A2, A5).

IRG: IIGP full score >= 60, length 300-450, IIGP match starts within residue 120, complete gene.
Controls: from IRG genera; exactly one MMR_HSR1 domain (>= 20 bits) starting within residue 120,
  >= 150 residues after it, length 300-450, IIGP < 60 or absent, not Era/Der/EngB at trusted
  cutoffs, complete gene; per genus as many as IRGs (same genomes first), seed 20261221.
Housekeeping: per IRG genome, the best Era, Der, EngB hit at the NCBIfam trusted cutoff.
"""
import argparse, csv, gzip, random, re
from collections import defaultdict
from pathlib import Path

SEED = 20261221
PILOT = {  # pilot proteins (RefSeq) for the overlap check, by sequence
    'WP_072976126.1': 'Flavobacterium saccharophilum', 'WP_035672166.1': 'Flavobacterium sp. 83',
    'WP_157991678.1': 'Caldimonas tepidiphila', 'WP_298236624.1': 'Azohydromonas sp.',
    'WP_197442568.1': 'Lignipirellula cremea', 'WP_020838810.1': 'Vibrio parahaemolyticus'}


def read_tc(hmm):
    tc, name = {}, None
    for line in open(hmm):
        if line.startswith('NAME'):
            name = line.split()[1]
        elif line.startswith('TC '):
            tc[name] = float(line.split()[1].rstrip(';'))
    return tc


def read_fasta(p):
    seqs, hdr, name, buf = {}, {}, None, []
    for line in open(p):
        if line.startswith('>'):
            if name:
                seqs[name] = ''.join(buf)
            name = line[1:].split()[0]; hdr[name] = line[1:].strip(); buf = []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = ''.join(buf)
    return seqs, hdr


def prodigal(h):
    """'G|CONTIG_N # s # e # strand # ID=..;partial=00;...' -> dict (None fields if not Prodigal)."""
    m = re.match(r'(\S+?)\|(\S+)_(\d+) # (\d+) # (\d+) # (-?1) # .*partial=(\d\d)', h)
    if not m:
        return dict(contig=None, start=None, end=None, strand=None, partial=None)
    return dict(contig=m.group(2), start=int(m.group(4)), end=int(m.group(5)),
                strand='+' if m.group(6) == '1' else '-', partial=m.group(7))


def taxonomy(p):
    t = {}
    with gzip.open(p, 'rt') as fh:
        for line in fh:
            g, tax = line.rstrip('\n').split('\t')
            ranks = dict(x.split('__', 1) for x in tax.split(';'))
            t[g] = ranks
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--search', required=True); ap.add_argument('--hmm', required=True)
    ap.add_argument('--tax232', required=True); ap.add_argument('--tax220', required=True)
    ap.add_argument('--pilot-prot', required=True, help='FASTA of pilot proteins (names contain WP_ ids)')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    S, out = Path(a.search), Path(a.out); out.mkdir(parents=True, exist_ok=True)
    tc = read_tc(a.hmm)
    full = defaultdict(dict)  # prot -> model -> full score
    for line in open(S / 'hits.tbl'):
        if line.startswith('#'):
            continue
        f = line.split()
        full[f[0]][f[2]] = float(f[5])
    doms = defaultdict(lambda: defaultdict(list))  # prot -> model -> [(score, env_from, env_to, ali_from)]
    for line in open(S / 'hits.domtbl'):
        if line.startswith('#'):
            continue
        f = line.split()
        doms[f[0]][f[3]].append((float(f[13]), int(f[19]), int(f[20]), int(f[17])))
    seqs, hdr = read_fasta(S / 'hits.faa')
    seqs = {k: v.rstrip('*') for k, v in seqs.items()}
    tlen = {k: len(v) for k, v in seqs.items()}  # protein length without the stop symbol
    t232, t220 = taxonomy(a.tax232), taxonomy(a.tax220)
    old = {g.split('_', 1)[1].split('.')[0].split('_')[-1] for g in t220}  # numeric part of GCA/GCF
    def is_new(g):
        return g.split('_', 1)[1].split('.')[0].split('_')[-1] not in old

    def row(p, extra):
        g = p.split('|')[0]; tx = t232.get(g, {})
        r = dict(genome=g, prot=p, length=tlen[p], genus=tx.get('g', ''), family=tx.get('f', ''),
                 phylum=tx.get('p', ''), species=tx.get('s', ''), new_vs_r220=is_new(g),
                 iigp=full[p].get('IIGP', ''), **prodigal(hdr.get(p, p)))
        r.update(extra); return r

    irg = []
    for p, m in full.items():
        if m.get('IIGP', 0) >= 60 and 300 <= tlen[p] <= 450 and doms[p]['IIGP']:
            start = min(d[3] for d in doms[p]['IIGP'])
            r = row(p, dict(iigp_ali_from=start))
            if start <= 120 and r['partial'] in ('00', None):
                irg.append(r)
    irg_genomes = {r['genome'] for r in irg}
    irg_genera = defaultdict(list)
    for r in irg:
        irg_genera[r['genus']].append(r)

    hk = []
    fam = {'era': 'Era', 'GTPase_EngA': 'Der', 'GTPase_YsxC': 'EngB'}
    best = {}
    for p, m in full.items():
        g = p.split('|')[0]
        if g not in irg_genomes:
            continue
        for model, role in fam.items():
            s = m.get(model, 0)
            if s >= tc[model] and s > best.get((g, role), (0, None))[0]:
                best[(g, role)] = (s, p)
    for (g, role), (s, p) in sorted(best.items()):
        r = row(p, dict(role=role, score=s))
        if r['partial'] in ('00', None):
            hk.append(r)
    hk_prots = {r['prot'] for r in hk}

    cand = defaultdict(list)
    genera = set(irg_genera)
    for p, m in full.items():
        g = p.split('|')[0]
        if t232.get(g, {}).get('g', '') not in genera or p in hk_prots:
            continue
        if m.get('IIGP', 0) >= 60 or any(m.get(x, 0) >= tc[x] for x in fam):
            continue
        d = [x for x in doms[p]['MMR_HSR1'] if x[0] >= 20]
        L = tlen[p]
        if len(d) != 1 or not (300 <= L <= 450):
            continue
        s, ef, et, af = d[0]
        if ef > 120 or L - et < 150:
            continue
        ychf = m.get('TIGR00092', 0)
        r = row(p, dict(mmr_score=s, mmr_env_from=ef, mmr_env_to=et, tail=L - et,
                        ychf_score=ychf, is_ychf=ychf >= tc.get('TIGR00092', 1e9), iigp_weak=0 < m.get('IIGP', 0) < 60))
        if r['partial'] in ('00', None):
            cand[r['genus']].append(r)
    def draw(cands, exclude_ychf):
        rng = random.Random(SEED)
        picked, short = [], {}
        for gen in sorted(irg_genera):
            need = len(irg_genera[gen])
            pool = sorted((r for r in cands.get(gen, []) if not (exclude_ychf and r['is_ychf'])), key=lambda r: r['prot'])
            same = [r for r in pool if r['genome'] in irg_genomes]; other = [r for r in pool if r['genome'] not in irg_genomes]
            rng.shuffle(same); rng.shuffle(other)
            pick = (same + other)[:need]
            if len(pick) < need:
                short[gen] = (need, len(pick))
            picked += pick
        return picked, short
    controls, short = draw(cand, False)          # amendment A2 as approved
    controls_nx, short_nx = draw(cand, True)     # alternative for the user's decision: YchF excluded

    # pilot overlap, by exact sequence (allowing a different first residue) or containment
    pilot_seqs, _ = read_fasta(a.pilot_prot)
    overlap = []
    for name, s in pilot_seqs.items():
        wp = next((w for w in PILOT if w in name), None)
        if not wp:
            continue
        hit = [r for r in irg if seqs.get(r['prot'], '')[1:] == s[1:] or s[1:] in seqs.get(r['prot'], '')]
        near = [p for p, m in full.items() if 'IIGP' in m and (seqs.get(p, '')[1:] == s[1:] or s[1:] in seqs.get(p, ''))]
        overlap.append(dict(pilot=wp, organism=PILOT[wp], in_irg_set=';'.join(r['prot'] for r in hit),
                            any_iigp_hit=';'.join(f"{p}:{full[p]['IIGP']}:{tlen[p]}" for p in near)))

    def write(name, rows):
        if not rows:
            (out / name).write_text(''); return
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(out / name, 'w') as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter='\t'); w.writeheader(); w.writerows(rows)
    write('irg.tsv', irg); write('housekeeping.tsv', hk); write('controls.tsv', controls)
    write('controls_noYchF.tsv', controls_nx)
    write('control_candidates.tsv', [r for v in cand.values() for r in v])
    write('control_candidates_counts.tsv', [dict(genus=g, irgs=len(irg_genera[g]), candidates=len(cand.get(g, [])),
                                                 ychf=sum(r['is_ychf'] for r in cand.get(g, [])),
                                                 iigp_weak=sum(r['iigp_weak'] for r in cand.get(g, [])))
                                            for g in sorted(irg_genera)])
    write('pilot_overlap.tsv', overlap)
    with open(out / 'sets.faa', 'w') as fh:
        done = set()
        for tag, rows in (('IRG', irg), ('CTRL', controls), ('CTRL', controls_nx), ('HK', hk)):
            for r in rows:
                if (r['prot'], tag) in done:
                    continue
                done.add((r['prot'], tag))
                fh.write(f">{r['prot']}|{tag}\n{seqs[r['prot']]}\n")
    n_iigp60 = sum(1 for m in full.values() if m.get('IIGP', 0) >= 60)
    print(f"IIGP>=60 proteins: {n_iigp60}; IRG set (length, start, complete): {len(irg)} proteins in "
          f"{len(irg_genomes)} genomes, {len(irg_genera)} genera, "
          f"{len({r['phylum'] for r in irg})} phyla (conjecture: 317 / 279 / 129 / 15)")
    print(f"new vs r220: {sum(r['new_vs_r220'] for r in irg)} IRGs")
    counts = {x: sum(r['role'] == x for r in hk) for x in ('Era', 'Der', 'EngB')}
    print(f"housekeeping: {len(hk)} {counts}")
    print(f"controls (A2): {len(controls)}, of which YchF {sum(r['is_ychf'] for r in controls)}, weak IRG-like "
          f"{sum(r['iigp_weak'] for r in controls)}; genera short: {len(short)} ({sum(n - k for n, k in short.values())} missing)")
    print(f"controls without YchF: {len(controls_nx)}, weak IRG-like {sum(r['iigp_weak'] for r in controls_nx)}; "
          f"genera short: {len(short_nx)} ({sum(n - k for n, k in short_nx.values())} missing)")
    for o in overlap:
        print('pilot', o)


if __name__ == '__main__':
    main()
