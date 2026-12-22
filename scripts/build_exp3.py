#!/usr/bin/env python
"""Experiment 3 panel: insertion swap (predictions file amendment A8).

Bacterial IRGs (all scored genes in data/windows_full):
  site s91 = after the residue aligned to Irga6 G91 (animals carry 5 residues, Irga6 92-96, here):
    16 named insertions (animal consensus, 11 animal, 4 protist) + 20 random 5-mers.
  five other loops (rule below), after the residue aligned to the loop's middle Irga6 residue:
    animal consensus + 5 random 5-mers each.
Controls (noYchF set): s91 by the IRG+control alignment: consensus + 20 random 5-mers.
Animal IRGs (10 genes, genomic windows): delete the 5 residues between the residues aligned to
  Irga6 91 and 97; and, as controls, 5 residues centred on each other loop's middle residue.

Random 5-mers: drawn from the gene's own loop composition = residues aligned to Irga6 coil
positions (PDB 1TQ4 chain A, residues 15-413 outside HELX_P / sheet ranges); seed per gene.
Codons: the host genome's most common codon for each amino acid (bacteria only; animal arm is
deletions only, so no new codons are needed).

Other-loop rule: Irga6 coil segments of >= 3 residues, not overlapping the P-loop (76-83),
the s91 site / switch I (91-111) or residue 159, with every residue aligned (non-gap) in >= 95%
of bacterial IRGs; insertion/deletion centred on the segment's middle residue.
"""
import argparse, csv, json, random
from pathlib import Path
from Bio import AlignIO, SeqIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

SEED = 20261221
EXCLUDE = set(range(76, 84)) | set(range(91, 112)) | {159}


def irga6_coil(cif):
    d = MMCIF2Dict(cif); ss = set()
    for ch, b, e in zip(d['_struct_conf.beg_auth_asym_id'], d['_struct_conf.beg_auth_seq_id'], d['_struct_conf.end_auth_seq_id']):
        if ch == 'A': ss |= set(range(int(b), int(e) + 1))
    for ch, b, e in zip(d['_struct_sheet_range.beg_auth_asym_id'], d['_struct_sheet_range.beg_auth_seq_id'], d['_struct_sheet_range.end_auth_seq_id']):
        if ch == 'A': ss |= set(range(int(b), int(e) + 1))
    coil = [p for p in range(15, 414) if p not in ss]
    segs, cur = [], [coil[0]]
    for p in coil[1:]:
        if p == cur[-1] + 1: cur.append(p)
        else: segs.append(cur); cur = [p]
    segs.append(cur)
    return set(coil), segs


def irga6_map(aln_path, ref_prefix):
    """id -> {irga6 position (1-based): residue index (0-based) in that sequence}"""
    aln = AlignIO.read(aln_path, 'fasta')
    ref = next(r for r in aln if r.id.startswith(ref_prefix))
    col2pos, n = {}, 0
    for i, ch in enumerate(str(ref.seq)):
        if ch != '-': n += 1; col2pos[i] = n
    out, seqs = {}, {}
    for r in aln:
        if r.id.startswith(ref_prefix):
            continue
        m, k = {}, -1
        for i, ch in enumerate(str(r.seq)):
            if ch != '-':
                k += 1
                if i in col2pos: m[col2pos[i]] = k
        out[r.id] = m; seqs[r.id] = str(r.seq)
    return out, aln, ref


def between(aln_row_seq, ref_seq, p_lo, p_hi):
    """residues strictly between the columns of Irga6 p_lo and p_hi"""
    n, c = 0, {}
    for i, ch in enumerate(ref_seq):
        if ch != '-': n += 1; c[n] = i
    return aln_row_seq[c[p_lo] + 1:c[p_hi]].replace('-', '')


def rand5(rng, comp):
    return ''.join(rng.choice(comp) for _ in range(5))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--windows', required=True); ap.add_argument('--aln-irg', required=True)
    ap.add_argument('--aln-all', required=True); ap.add_argument('--usage', required=True)
    ap.add_argument('--ctrl-ids', required=True); ap.add_argument('--insertions', required=True)
    ap.add_argument('--cif', required=True); ap.add_argument('--animal', required=True, help='dir with animal_genes.json, *.fa, animal.aln')
    ap.add_argument('--out', required=True)
    ap.add_argument('--n-random-site', type=int, default=20); ap.add_argument('--n-random-loop', type=int, default=5)
    a = ap.parse_args()
    W, A, out = Path(a.windows), Path(a.animal), Path(a.out); out.mkdir(parents=True, exist_ok=True)
    genes = list(csv.DictReader(open(W / 'genes.tsv'), delimiter='\t'))
    prot = {r.id: str(r.seq) for r in SeqIO.parse(W / 'prot.fa', 'fasta')}
    wins = {r.id: str(r.seq) for r in SeqIO.parse(W / 'short_8192.fa', 'fasta')}
    usage = json.load(open(a.usage))
    ctrl_keep = {l.strip() for l in open(a.ctrl_ids) if l.strip()}
    named = [l.rstrip('\n').split('\t')[:3] for l in open(a.insertions) if l.strip() and not l.startswith('#')]
    consensus = next(x[2] for x in named if x[1] == 'consensus')
    coil, segs = irga6_coil(a.cif)
    mi, aln_i, ref_i = irga6_map(a.aln_irg, 'Irga6')
    ma, aln_a, ref_a = irga6_map(a.aln_all, 'Irga6')
    bac_rows = [str(r.seq) for r in aln_i if not r.id.startswith('Irga6')]
    col, n = {}, 0
    for i, ch in enumerate(str(ref_i.seq)):
        if ch != '-': n += 1; col[n] = i
    occ = lambda p: sum(q[col[p]] != '-' for q in bac_rows) / len(bac_rows)
    loops = [sg for sg in segs if len(sg) >= 3 and not (set(sg) & EXCLUDE) and min(occ(p) for p in sg) >= 0.95]
    loop_mid = [sg[len(sg) // 2] for sg in loops]
    print('other loops (Irga6 middle residue):', loop_mid)
    assert len(loop_mid) == 5, loop_mid

    V, used_windows, sites = [], {}, []

    def add(arm, name, site, after_pos, kind, aa, ins_nt, del_nt, win_pos):
        V.append(dict(id=f'{name}|{site}|{kind}|{len(V)}', arm=arm, name=name, site=site, irga6_after=after_pos,
                      kind=kind, aa=aa, ins=ins_nt, dele=del_nt, win_pos=win_pos))

    for g in genes:
        name, role, pid = g['name'], g['role'], g['protein_id']
        if role == 'IRG':
            m, arm = mi.get(pid), 'bac_ins'
        elif role == 'CTRL' and pid in ctrl_keep:
            m, arm = ma.get(pid), 'ctrl_ins'
        else:
            continue
        if not m or 91 not in m:
            sites.append((name, role, 's91', 'skip: no residue aligned to Irga6 91')); continue
        p = prot[name]; use = usage[g['assembly']]
        comp = [p[k] for q, k in m.items() if q in coil]
        rng = random.Random(f'{SEED}:{name}')
        off = int(g['short_cds_off'])
        enc = lambda aa: ''.join(use[x][0] for x in aa)
        wp = off + 3 * (m[91] + 1)
        row = (aln_i if arm == 'bac_ins' else aln_a)
        rseq = next(str(r.seq) for r in row if r.id == pid)
        existing = between(rseq, str((ref_i if arm == 'bac_ins' else ref_a).seq), 91, 97)
        sites.append((name, role, 's91', f'after residue {m[91] + 1} ({p[m[91]]}); residues already between 91 and 97: {len(existing)}'))
        if arm == 'bac_ins':
            for lab, grp, aa in named:
                add(arm, name, 's91', 91, f'{grp}:{lab}', aa, enc(aa), 0, wp)
        else:
            add(arm, name, 's91', 91, 'consensus:LKDED', consensus, enc(consensus), 0, wp)
        for j in range(a.n_random_site):
            aa = rand5(rng, comp); add(arm, name, 's91', 91, f'random:{j}', aa, enc(aa), 0, wp)
        if arm == 'bac_ins':
            for q in loop_mid:
                if q not in m:
                    sites.append((name, role, f'L{q}', 'skip: gap')); continue
                wq = off + 3 * (m[q] + 1)
                add(arm, name, f'L{q}', q, 'consensus:LKDED', consensus, enc(consensus), 0, wq)
                for j in range(a.n_random_loop):
                    aa = rand5(rng, comp); add(arm, name, f'L{q}', q, f'random:{j}', aa, enc(aa), 0, wq)
        used_windows[name] = wins[name]

    # animal deletions
    meta = json.load(open(A / 'animal_genes.json'))
    mA, aln_A, ref_A = irga6_map(A / 'animal.aln', 'Irga6')
    for lab, g in meta.items():
        if not g['translation_ok'] or lab not in mA:
            continue
        m = mA[lab]; region = open(A / f'{lab}.fa').read().split('\n')[1]
        pos, ex = g['cds_pos'], g['exon_of_cds_base']
        rseq = next(str(r.seq) for r in aln_A if r.id == lab)
        ins = between(rseq, str(ref_A.seq), 91, 97)
        dels = []
        if len(ins) == 5 and 91 in m:
            dels.append(('s91', 91, m[91] + 1))           # residues m[91]+1 .. m[91]+5
        else:
            sites.append((lab, 'animal', 's91', f'skip: {len(ins)} residues between 91 and 97'))
        for q in loop_mid:
            if all(x in m for x in range(q - 2, q + 3)) and m[q + 2] - m[q - 2] == 4:
                dels.append((f'L{q}', q, m[q - 2]))
            else:
                sites.append((lab, 'animal', f'L{q}', 'skip: gap in 5-residue span'))
        spans = []
        for site, q, r0 in dels:
            b = [pos[3 * r0 + k] for k in range(15)]
            same_exon = len({ex[3 * r0 + k] for k in range(15)}) == 1 and b == list(range(b[0], b[0] + 15))
            if not same_exon:
                sites.append((lab, 'animal', site, 'skip: crosses an exon boundary')); continue
            spans.append((site, q, r0, b[0]))
        if not any(s[0] == 's91' for s in spans):
            continue
        lo, hi = min(s[3] for s in spans), max(s[3] for s in spans) + 15
        c = (lo + hi) // 2; w0 = max(0, min(len(region) - 8192, c - 4096))
        win = region[w0:w0 + 8192]; assert len(win) == 8192
        name = f'animal|{lab}'
        for site, q, r0, b0 in spans:
            wp = b0 - w0
            if wp < 300 or wp + 15 > 8192 - 300:
                sites.append((lab, 'animal', site, 'skip: too close to window edge')); continue
            aa = g['prot'][r0:r0 + 5]
            add('animal_del', name, site, q, 'deletion', aa, '', 15, wp)
            sites.append((lab, 'animal', site, f'delete residues {r0 + 1}-{r0 + 5} ({aa}), exon {ex[3 * r0] + 1}/{g["n_exons"]}'))
        used_windows[name] = win

    with open(out / 'variants.jsonl', 'w') as fh:
        for v in V: fh.write(json.dumps(v) + '\n')
    with open(out / 'windows.fa', 'w') as fh:
        for k, s in used_windows.items(): fh.write(f'>{k}\n{s}\n')
    with open(out / 'sites.tsv', 'w') as fh:
        fh.write('name\trole\tsite\tnote\n')
        for x in sites: fh.write('\t'.join(map(str, x)) + '\n')
    from collections import Counter
    print('variants by arm:', dict(Counter(v['arm'] for v in V)), 'windows:', len(used_windows))
    print('skips:', Counter(x[3].split(':')[0] for x in sites if x[3].startswith('skip')))


if __name__ == '__main__':
    main()
