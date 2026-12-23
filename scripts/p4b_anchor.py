#!/usr/bin/env python
"""A12 / P4b (docs/predictions_2026-12-22_p4b.md): anchor each P4 control on its switch I Thr.
Step 1 (this script, --step anchor): find the Thr (Route 1 structure, Route 2 sequence), transfer to
members; writes results/p4b/anchors.tsv and families.tsv. Reads no residue at Thr + 4.
Step 2 (--step readout): residue and Evo 2 percentile at Thr + 4; P4b test; writes readout.json."""
import argparse, csv, json, subprocess, sys, time, urllib.request
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
from r106_map import blast_hits, hsp_map, pdb_seqmap, COL, ROWS, THREE  # noqa
from Bio.PDB import MMCIFParser

D, R = Path('data/r106'), Path('results/p4b'); R.mkdir(parents=True, exist_ok=True)
GTP_STATE = {'GTP', 'GNP', 'GCP', 'GSP'}; FLUORIDE = {'ALF', 'AF3', 'BEF'}


def own_idx(pid, irga6_pos):
    s = ROWS[pid]; c = COL[irga6_pos]
    return None if s[c] == '-' else sum(ch != '-' for ch in s[:c])


def read_fasta(p):
    out, n = {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; out[n] = ''
        else: out[n] += l.strip()
    return out


def ligands(entries):
    """RCSB GraphQL: entry -> set of nonpolymer comp ids."""
    out = {}
    for i in range(0, len(entries), 100):
        ids = entries[i:i + 100]
        q = '{entries(entry_ids:%s){rcsb_id nonpolymer_entities{pdbx_entity_nonpoly{comp_id}}}}' % json.dumps(ids)
        req = urllib.request.Request('https://data.rcsb.org/graphql', data=json.dumps({'query': q}).encode(),
                                     headers={'Content-Type': 'application/json', 'User-Agent': 'irg-evo2-p4b'})
        for e in json.load(urllib.request.urlopen(req, timeout=60))['data']['entries']:
            out[e['rcsb_id']] = {n['pdbx_entity_nonpoly']['comp_id'] for n in (e['nonpolymer_entities'] or [])}
        time.sleep(0.5)
    return out


def route1(rep_id, rep_seq, hits, lig):
    """First qualifying hit (rank order): returns dict or None, plus a log of what was tried."""
    krep = own_idx(rep_id, 82)
    log = []
    if krep is None or rep_seq[krep] != 'K':
        return None, ['rep has no P-loop Lys in the Irga6 K82 column']
    for h in hits:
        if not (h['evalue'] <= 1e-10 and h['ident'] / h['alen'] >= 0.25): continue
        _, pdb, chain = h['id'].split('|'); pdb = pdb.upper()
        L = lig.get(pdb, set())
        if 'MG' not in L or not (L & GTP_STATE or ('GDP' in L and L & FLUORIDE)): continue
        m = hsp_map(h)
        if krep not in m: log.append(f'{pdb}_{chain}: P-loop Lys not in the BLAST alignment'); continue
        kseq = m[krep]
        try:
            f, smap = pdb_seqmap(pdb, chain)
            ch = MMCIFParser(QUIET=True).get_structure('x', str(f))[0][chain]
        except Exception as e:
            log.append(f'{pdb}_{chain}: {type(e).__name__}'); continue
        het = [r for r in ch if r.id[0] != ' ' and r.id[0] != 'W']
        names = {r.get_resname() for r in het}
        if not (names & GTP_STATE or ('GDP' in names and names & FLUORIDE)):
            log.append(f'{pdb}_{chain}: no GTP-state nucleotide in this chain'); continue
        mgs = [a for r in het if r.get_resname() == 'MG' for a in r]
        if not mgs: log.append(f'{pdb}_{chain}: no Mg in this chain'); continue
        auth2seq = {v: k for k, v in smap.items() if v is not None}
        cands = []
        for r in ch:
            if r.id[0] != ' ' or r.get_resname() != 'THR' or 'OG1' not in r: continue
            sid = auth2seq.get((r.id[1], r.id[2].strip()))
            if sid is None: continue
            d = min(r['OG1'] - mg for mg in mgs)
            if d <= 2.6 and 10 <= sid - kseq <= 50: cands.append((d, sid, r.id[1]))
        if not cands: log.append(f'{pdb}_{chain}: no Thr OG1 <= 2.6 A from Mg at Lys+10..50'); continue
        d, sid, auth = min(cands)
        inv = {v: k for k, v in m.items()}
        if sid not in inv: log.append(f'{pdb}_{chain}: Thr{auth} not aligned to the rep'); continue
        qi = inv[sid]
        if rep_seq[qi] != 'T': log.append(f'{pdb}_{chain}: rep residue at Thr{auth} is {rep_seq[qi]}'); continue
        return dict(route='structure', structure=f'{pdb}_{chain}', title=h['defn'].split('  ', 1)[-1][:60],
                    identity=round(h['ident'] / h['alen'], 3), thr_auth=auth, thr_mg_dist=round(float(d), 2),
                    rep_thr=qi, rep_k=krep, spacing=qi - krep), log
    return None, log + ['no qualifying structure']


def family_aln(fam, members, seqs):
    fa = D / f'p4b_{fam}.faa'
    with open(fa, 'w') as fh:
        for p in members: fh.write(f'>{p}\n{seqs[p]}\n')
    if len(members) == 1: return {members[0]: seqs[members[0]]}
    out = subprocess.run(['mafft', '--auto', '--quiet', str(fa)], capture_output=True, text=True).stdout
    al, n = {}, None
    for l in out.split('\n'):
        if l.startswith('>'): n = l[1:].split()[0]; al[n] = ''
        elif n: al[n] += l.strip().upper()
    return al


def col_of(alrow, idx):
    k = -1
    for i, ch in enumerate(alrow):
        if ch != '-':
            k += 1
            if k == idx: return i


def idx_at(alrow, c):
    return None if alrow[c] == '-' else sum(ch != '-' for ch in alrow[:c])


def route2(rep_id, al):
    """Sequence rule: family column with >= 80% Thr, rep residue at Lys+15..30; highest Thr share, tie -> nearest +20."""
    krep = own_idx(rep_id, 82)
    if krep is None: return None
    rep = al[rep_id]; n = len(al); cands = []
    for c in range(len(rep)):
        qi = idx_at(rep, c)
        if qi is None or not 15 <= qi - krep <= 30: continue
        share = sum(r[c] == 'T' for r in al.values()) / n
        if share >= 0.8: cands.append((-share, abs(qi - krep - 20), qi))
    if not cands: return None
    s, _, qi = min(cands)
    return dict(route='sequence', rep_thr=qi, rep_k=krep, spacing=qi - krep, thr_share=round(-s, 3))


def anchor():
    ctrl = list(csv.DictReader(open(D / 'controls.tsv'), delimiter='\t'))
    seqs = read_fasta(D / 'controls.faa')
    fams = defaultdict(list)
    for c in ctrl: fams[c['family']].append(c['protein_id'])
    rep_of = {c['family']: c['family_rep'] for c in ctrl}
    hits = blast_hits(D / 'blast_pdb_p4b.xml')
    hits = {q.split()[0]: v for q, v in hits.items()}
    entries = sorted({h['id'].split('|')[1].upper() for v in hits.values() for h in v
                      if h['evalue'] <= 1e-10 and h['ident'] / h['alen'] >= 0.25})
    lig = ligands(entries)
    print('qualifying PDB entries by threshold:', len(entries), '| with Mg + GTP-state ligand:',
          sum(1 for e in entries if 'MG' in lig.get(e, set()) and (lig[e] & GTP_STATE or ('GDP' in lig[e] and lig[e] & FLUORIDE))))
    fam_rows, alns, r1 = [], {}, {}
    for fam in sorted(fams):
        rep = rep_of[fam]
        a, log = route1(rep, seqs[rep], hits.get(rep, []), lig)
        alns[fam] = family_aln(fam, fams[fam], seqs)
        r2 = route2(rep, alns[fam]) if len(fams[fam]) >= 3 else None
        r1[fam] = a
        fam_rows.append(dict(family=fam, rep=rep, size=len(fams[fam]), route1=a, route1_log=log[-3:], route2=r2))
    # Route 2 validation on Route 1 families with spacing 15-30
    val = [f for f in fam_rows if f['route1'] and 15 <= f['route1']['spacing'] <= 30 and f['size'] >= 3]
    agree = [f['family'] for f in val if f['route2'] and f['route2']['rep_thr'] == f['route1']['rep_thr']]
    r2_ok = len(val) >= 2 and len(agree) / len(val) >= 2 / 3
    valid = dict(judged=[f['family'] for f in val], agree=agree, route2_used=r2_ok)
    print('Route 2 validation:', valid)
    rows = []
    for f in fam_rows:
        fam = f['family']; use = f['route1'] or (f['route2'] if r2_ok else None)
        f['used'] = use['route'] if use else 'unresolved'
        al = alns[fam]
        for c in ctrl:
            if c['family'] != fam: continue
            pid = c['protein_id']; r = dict(protein_id=pid, name=c['name'], genus=c['genus'], family=fam, route=f['used'],
                                           mafft106=c['mafft106'], thr=None, status='unresolved')
            if use:
                k = own_idx(pid, 82)
                if k is None or seqs[pid][k] != 'K': r['status'] = 'unanchored: no P-loop Lys'
                else:
                    col = col_of(al[f['rep']], use['rep_thr']); mi = idx_at(al[pid], col)
                    if mi is None or seqs[pid][mi] != 'T': r['status'] = 'unanchored: no Thr at the anchor'
                    elif mi + 4 >= len(seqs[pid]): r['status'] = 'unanchored: sequence ends'
                    else: r.update(thr=mi, status='anchored', spacing=mi - k)
            rows.append(r)
    with open(R / 'anchors.tsv', 'w') as fh:
        keys = ['protein_id', 'name', 'genus', 'family', 'route', 'status', 'mafft106', 'thr', 'spacing']
        w = csv.DictWriter(fh, keys, delimiter='\t', extrasaction='ignore'); w.writeheader(); w.writerows(rows)
    json.dump(dict(families=fam_rows, route2_validation=valid), open(R / 'families.json', 'w'), indent=1, default=str)
    st = Counter(r['status'] for r in rows)
    print('controls:', dict(st), '| anchored genera:', len({r['genus'] for r in rows if r['status'] == 'anchored'}))
    for f in fam_rows:
        a = f['route1']
        print(f"{f['family']} n={f['size']:>2} used={f['used']:<10} "
              + (f"{a['structure']} {a['title'][:38]:<38} id={a['identity']} Thr{a['thr_auth']} Mg {a['thr_mg_dist']} Å spacing K+{a['spacing']}" if a else f"route1: {f['route1_log'][-1]}")
              + (f" | route2 K+{f['route2']['spacing']} share {f['route2']['thr_share']}" if f['route2'] else ''))


def readout():
    from analyze_full import certainty  # noqa
    from build_panel import irg_keys  # noqa
    from scipy.stats import mannwhitneyu
    seqs = read_fasta(D / 'controls.faa')
    rows = list(csv.DictReader(open(R / 'anchors.tsv'), delimiter='\t'))
    genes = {g['name']: g for g in csv.DictReader(open('data/windows_full/genes.tsv'), delimiter='\t')}
    fp = np.load('results/full/merged/fastpass.npz')
    ki = irg_keys('data/align/full_irg.aln')
    prot = read_fasta('data/windows_full/prot.fa')
    gi = defaultdict(list); irg_t = [0, 0]
    for nm, g in genes.items():
        if g['role'] != 'IRG': continue
        k = [i for i, (lab, _) in ki.get(g['protein_id'], {}).items() if lab == 'res106']
        if not k: continue
        gi[g['genus']].append(certainty(fp, g)[1][k[0]])
        irg_t[1] += 1; irg_t[0] += k[0] >= 4 and prot[nm][k[0] - 4] == 'T'
    xi = {k: float(np.median(v)) for k, v in gi.items()}
    an = [r for r in rows if r['status'] == 'anchored']
    for r in an:
        i = int(r['thr']) + 4; r['aa'] = seqs[r['protein_id']][i]; r['idx'] = i
        r['pct'] = float(certainty(fp, genes[r['name']])[1][i])

    def test(sub):
        gc = defaultdict(list)
        for r in sub: gc[r['genus']].append(r['pct'])
        xc = {k: float(np.median(v)) for k, v in gc.items()}
        o = dict(n_ctrl=len(sub), ctrl_genera=len(xc), irg_genera=len(xi), irg_median=round(float(np.median(list(xi.values()))), 1),
                 ctrl_median=round(float(np.median(list(xc.values()))), 1) if xc else None)
        if len(xc) >= 30:
            p = float(mannwhitneyu(list(xi.values()), list(xc.values()), alternative='greater').pvalue)
            o['p_one_sided'] = p
            o['verdict'] = 'PASS' if p < 0.01 else ('FAIL, opposite direction' if o['ctrl_median'] > o['irg_median'] else 'FAIL, no clear difference')
        else:
            o['p_one_sided'] = float(mannwhitneyu(list(xi.values()), list(xc.values()), alternative='greater').pvalue) if len(xc) >= 3 else None
            o['verdict'] = 'too few anchored controls to test'
        acid = sum(r['aa'] in 'DE' for r in sub)
        o['acidic'] = acid; o['frac_acidic'] = round(acid / len(sub), 3) if sub else None
        o['identity_verdict'] = (None if not sub else 'consistent with the conjecture' if acid / len(sub) <= 0.2
                                 else 'against the conjecture' if acid / len(sub) >= 0.5 else 'mixed')
        o['residues'] = dict(Counter(r['aa'] for r in sub).most_common())
        o['same_as_mafft106'] = sum(int(r['idx']) == int(r['mafft106']) for r in sub)
        return o

    ro = dict(planned=test(an), exploratory_without_F01_F02=test([r for r in an if r['family'] not in ('F01', 'F02')]),
              irg_thr_at_minus4=dict(n=irg_t[1], thr=irg_t[0]),
              by_family={f: dict(n=sum(r['family'] == f for r in an), residues=dict(Counter(r['aa'] for r in an if r['family'] == f).most_common()),
                                 pct_median=round(float(np.median([r['pct'] for r in an if r['family'] == f])), 1))
                         for f in sorted({r['family'] for r in an})})
    with open(R / 'anchored_residues.tsv', 'w') as fh:
        w = csv.DictWriter(fh, ['protein_id', 'genus', 'family', 'route', 'thr', 'idx', 'aa', 'pct', 'mafft106'], delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(an)
    json.dump(ro, open(R / 'readout.json', 'w'), indent=1)
    print(json.dumps(ro, indent=1))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--step', choices=['anchor', 'readout'], required=True)
    a = ap.parse_args()
    anchor() if a.step == 'anchor' else readout()
