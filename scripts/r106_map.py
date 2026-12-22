#!/usr/bin/env python
"""A11 steps 3-5 (docs/predictions_2026-12-22_r106.md): one structure per control family, TM-align onto
Irga6 (1TPZ A, GDP; 1TQ2 A, GMPPNP), the residue paired with Irga6 E106, mapped to every family member.
Exploratory: P4 re-read at the structural positions with the existing fast-pass scores.
Writes results/r106/{families.tsv, controls.tsv, readout.json}."""
import csv, json, re, subprocess, sys, urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser, PDBParser, PDBIO, Select
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
sys.path.insert(0, str(Path(__file__).parent))

D, R = Path('data/r106'), Path('results/r106'); R.mkdir(parents=True, exist_ok=True); (D / 'struct').mkdir(exist_ok=True)
THREE = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
         'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V', 'MSE': 'M'}
REFS = {'1TPZ': 'A', '1TQ2': 'A'}
CUT = 3.5


def blast_hits(xml):
    """{query_def: [hit dicts in rank order]} from BLAST XML (best HSP per hit)."""
    out = {}
    root = ET.parse(xml).getroot()
    for it in root.iter('Iteration'):
        q = it.findtext('Iteration_query-def'); hs = []
        for h in it.iter('Hit'):
            hsp = h.find('Hit_hsps/Hsp')
            hs.append(dict(id=h.findtext('Hit_id'), defn=h.findtext('Hit_def'), acc=h.findtext('Hit_accession'),
                           evalue=float(hsp.findtext('Hsp_evalue')), ident=int(hsp.findtext('Hsp_identity')),
                           alen=int(hsp.findtext('Hsp_align-len')), qfrom=int(hsp.findtext('Hsp_query-from')),
                           qto=int(hsp.findtext('Hsp_query-to')), hfrom=int(hsp.findtext('Hsp_hit-from')),
                           hto=int(hsp.findtext('Hsp_hit-to')), qseq=hsp.findtext('Hsp_qseq'), hseq=hsp.findtext('Hsp_hseq')))
        out[q] = hs
    return out


def hsp_map(h):
    """query index (0-based) -> hit index (1-based), aligned pairs only."""
    m, qi, hi = {}, h['qfrom'] - 1, h['hfrom']
    for a, b in zip(h['qseq'], h['hseq']):
        if a != '-' and b != '-': m[qi] = hi
        if a != '-': qi += 1
        if b != '-': hi += 1
    return m


def fetch(url, path):
    if not path.exists():
        urllib.request.urlretrieve(url, path)
    return path


def pdb_seqmap(pdb, chain):
    """PDB entry chain: SEQRES index (1-based) -> (auth residue number, insertion code) if observed, else None."""
    f = fetch(f'https://files.rcsb.org/download/{pdb}.cif', D / 'struct' / f'{pdb}.cif')
    d = MMCIF2Dict(str(f)); m = {}
    for sid, ch, num, ins, mon in zip(d['_pdbx_poly_seq_scheme.seq_id'], d['_pdbx_poly_seq_scheme.pdb_strand_id'],
                                      d['_pdbx_poly_seq_scheme.pdb_seq_num'], d['_pdbx_poly_seq_scheme.pdb_ins_code'],
                                      d['_pdbx_poly_seq_scheme.pdb_mon_id']):
        if ch == chain:
            m[int(sid)] = None if mon == '?' else (int(num), '' if ins in ('.', '?') else ins)
    return f, m


def load_chain(path, chain):
    s = (MMCIFParser(QUIET=True) if str(path).endswith('.cif') else PDBParser(QUIET=True)).get_structure('x', str(path))
    return s[0][chain]


class Keep(Select):
    def __init__(self, ids): self.ids = ids
    def accept_residue(self, r): return (r.id[1], r.id[2].strip()) in self.ids and 'CA' in r


def write_frag(chain, ids, out):
    io = PDBIO(); io.set_structure(chain); io.save(str(out), Keep(set(ids)))
    res = [r for r in chain if (r.id[1], r.id[2].strip()) in set(ids) and 'CA' in r]
    return res


def tmalign(mobile_pdb, fixed_pdb, tag):
    mat = D / 'struct' / f'{tag}.mat'
    out = subprocess.run(['TMalign', str(mobile_pdb), str(fixed_pdb), '-m', str(mat)], capture_output=True, text=True).stdout
    lines = out.split('\n')
    k = next(i for i, l in enumerate(lines) if l.startswith('(":" denotes'))
    s1, s2 = lines[k + 1], lines[k + 3]
    tm = [float(x) for x in re.findall(r'TM-score= ([\d.]+)', out)]
    rows = [l.split() for l in open(mat).read().split('\n')[2:5]]
    t = np.array([float(r[1]) for r in rows]); U = np.array([[float(x) for x in r[2:5]] for r in rows])
    return s1, s2, t, U, tm


def _aln():
    from Bio import AlignIO
    aln = AlignIO.read('data/align/full_all.aln', 'fasta')
    ref = next(str(r.seq) for r in aln if r.id.startswith('Irga6'))
    col, k = {}, 0
    for i, ch in enumerate(ref):
        if ch != '-': k += 1; col[k] = i
    return col, {r.id: str(r.seq) for r in aln}


COL, ROWS = _aln()


def switch_need(pid):
    """Rep residues (0-based) in the MAFFT columns of Irga6 98-112; if all gaps there, the residues between
    the nearest aligned residues outside that span."""
    s = ROWS[pid]
    idx = lambda c: sum(1 for ch in s[:c] if ch != '-')
    inside = [idx(COL[p]) for p in range(98, 113) if s[COL[p]] != '-']
    if inside:
        return list(range(min(inside), max(inside) + 1))
    lo = next(idx(COL[p]) for p in range(97, 0, -1) if s[COL[p]] != '-')
    hi = next(idx(COL[p]) for p in range(113, 414) if s[COL[p]] != '-')
    return list(range(lo, hi + 1))


def main():
    ctrl = list(csv.DictReader(open(D / 'controls.tsv'), delimiter='\t'))
    fams = list(csv.DictReader(open(D / 'families.tsv'), delimiter='\t'))
    take = []
    for f in fams:
        take.append(f)
        if float(f['cum_frac']) >= 0.9: break
    seqs, n = {}, None
    for l in open(D / 'controls.faa'):
        if l.startswith('>'): n = l[1:].strip(); seqs[n] = ''
        else: seqs[n] += l.strip()
    meta = {}
    for r in csv.DictReader(open('data/full_sets/controls_noYchF.tsv'), delimiter='\t'):
        meta[r['prot'].split('|')[1]] = r
    bp, bs = blast_hits(D / 'blast_pdb_local.xml'), blast_hits(D / 'blast_swissprot_local.xml')
    byid = {c['protein_id']: c for c in ctrl}

    # Irga6 references: G domain fragments 60-260
    refs = {}
    for pdb, ch in REFS.items():
        f = fetch(f'https://files.rcsb.org/download/{pdb}.cif', D / 'struct' / f'{pdb}.cif')
        c = load_chain(f, ch)
        res = write_frag(c, [(i, '') for i in range(60, 261)], D / 'struct' / f'{pdb}_{ch}_G.pdb')
        refs[pdb] = res

    fam_rows, eq = [], {}  # eq[(family, ref)] = rep index or None
    for f in take:
        fam, rep = f['family'], f['rep']; rc = byid[rep]
        need = switch_need(rep)
        m = meta[rep]; g0, g1 = max(0, int(m['mmr_env_from']) - 1 - 10), min(len(seqs[rep]), int(m['mmr_env_to']) + 10)
        chosen = None
        for src, hits in (('pdb', bp.get(fam, [])), ('swissprot', bs.get(fam, []))):
            for h in hits:
                if h['evalue'] > 1e-10 or h['ident'] / h['alen'] < 0.25: continue
                hm = hsp_map(h)
                if not need or any(i not in hm for i in need): continue
                if src == 'pdb':
                    pid = h['acc'].split('_')[0] if '_' in h['acc'] else h['id'].split('|')[1]
                    chn = h['acc'].split('_')[1] if '_' in h['acc'] else h['id'].split('|')[2]
                    try:
                        path, sm = pdb_seqmap(pid.upper(), chn)
                    except Exception:
                        continue
                    if any(sm.get(hm[i]) is None for i in need): continue
                    chain = load_chain(path, chn); label = f'PDB {pid.upper()} {chn}'
                    to_res = lambda hi, sm=sm: sm.get(hi)
                else:
                    acc = h['acc'].split('.')[0]
                    try:
                        api = json.load(urllib.request.urlopen(f'https://alphafold.ebi.ac.uk/api/prediction/{acc}', timeout=60))[0]
                        path = fetch(api['pdbUrl'], D / 'struct' / f'AF-{acc}.pdb')
                    except Exception:
                        continue
                    chain = load_chain(path, 'A'); label = f'AFDB {acc}'
                    to_res = lambda hi: (hi, '')
                chosen = dict(src=src, label=label, defn=h['defn'][:120], ident=round(h['ident'] / h['alen'], 3),
                              evalue=h['evalue'], hm=hm, chain=chain, to_res=to_res)
                break
            if chosen: break
        row = dict(family=fam, rep=rep, size=int(f['size']))
        if not chosen:
            row.update(structure='none', note='unresolved: no qualifying PDB or Swiss-Prot hit')
            fam_rows.append(row); continue
        row.update(structure=chosen['label'], hit=chosen['defn'], identity=chosen['ident'], evalue=chosen['evalue'])
        # family G-domain fragment (rep envelope +- 10 mapped to the structure)
        ids = [chosen['to_res'](chosen['hm'][i]) for i in range(g0, g1) if i in chosen['hm']]
        ids = [x for x in ids if x]
        frag = D / 'struct' / f'{fam}_G.pdb'
        fres = write_frag(chosen['chain'], ids, frag)
        # structure residue -> rep index
        inv = {}
        for qi, hi in chosen['hm'].items():
            rr = chosen['to_res'](hi)
            if rr: inv[rr] = qi
        for pdb in REFS:
            s1, s2, t, U, tm = tmalign(frag, D / 'struct' / f'{pdb}_A_G.pdb', f'{fam}_{pdb}')
            ia = ib = 0; pairs = {}
            for a, b in zip(s1, s2):
                if a != '-' and b != '-': pairs[refs[pdb][ib].id[1]] = fres[ia]
                if a != '-': ia += 1
                if b != '-': ib += 1
            def pair(irga):
                r = pairs.get(irga)
                if r is None: return None, None, None
                x = U @ r['CA'].coord + t; d = float(np.linalg.norm(x - refs[pdb][[q.id[1] for q in refs[pdb]].index(irga)]['CA'].coord))
                return r, THREE.get(r.get_resname(), 'X'), d
            r106, a106, d106 = pair(106); _, a82, d82 = pair(82); _, a102, d102 = pair(102)
            ok = a82 == 'K' and a102 == 'T'
            row.update({f'{pdb}_TM': round(tm[1] if len(tm) > 1 else tm[0], 3), f'{pdb}_K82': a82, f'{pdb}_T102': a102,
                        f'{pdb}_res106': a106, f'{pdb}_d106': round(d106, 2) if d106 is not None else None,
                        f'{pdb}_superposition_ok': ok})
            if not ok:
                eq[(fam, pdb)] = ('unreliable', None)
            elif r106 is None or d106 > CUT:
                eq[(fam, pdb)] = ('no equivalent', None)
            else:
                qi = inv.get((r106.id[1], r106.id[2].strip()))
                eq[(fam, pdb)] = ('ok', qi) if qi is not None else ('no equivalent in rep', None)
            row[f'{pdb}_status'] = eq[(fam, pdb)][0]
            row[f'{pdb}_rep_index'] = eq[(fam, pdb)][1]
        fam_rows.append(row)

    # map to members via a MAFFT alignment of each family
    out_rows = []
    for f in take:
        fam, rep = f['family'], f['rep']
        mem = [c for c in ctrl if c['family'] == fam]
        if len(mem) > 1:
            fa = D / f'{fam}.faa'; fa.write_text(''.join(f">{c['protein_id']}\n{seqs[c['protein_id']]}\n" for c in mem))
            al = subprocess.run(['mafft', '--auto', '--quiet', str(fa)], capture_output=True, text=True).stdout
            A, nm = {}, None
            for l in al.split('\n'):
                if l.startswith('>'): nm = l[1:].strip(); A[nm] = ''
                elif nm: A[nm] += l.strip()
        else:
            A = {rep: seqs[rep]}
        def col_of(pid, idx):
            k = -1
            for j, ch in enumerate(A[pid]):
                if ch != '-': k += 1
                if k == idx and ch != '-': return j
        for c in mem:
            r = dict(protein_id=c['protein_id'], name=c['name'], genus=c['genus'], family=fam, aa_mafft106=c['aa_mafft106'],
                     mafft106=c['mafft106'])
            for pdb in REFS:
                st, qi = eq.get((fam, pdb), ('unresolved', None))
                if st == 'ok':
                    j = col_of(rep, qi); s = A[c['protein_id']]
                    if s[j] == '-':
                        r[f'{pdb}_status'] = 'gap'; r[f'{pdb}_idx'] = ''; r[f'{pdb}_aa'] = ''
                    else:
                        idx = sum(1 for ch in s[:j] if ch != '-')
                        r[f'{pdb}_status'] = 'ok'; r[f'{pdb}_idx'] = idx; r[f'{pdb}_aa'] = seqs[c['protein_id']][idx]
                else:
                    r[f'{pdb}_status'] = st; r[f'{pdb}_idx'] = ''; r[f'{pdb}_aa'] = ''
            out_rows.append(r)
    for c in ctrl:
        if c['family'] not in {f['family'] for f in take}:
            out_rows.append(dict(protein_id=c['protein_id'], name=c['name'], genus=c['genus'], family=c['family'],
                                 aa_mafft106=c['aa_mafft106'], mafft106=c['mafft106'],
                                 **{f'{p}_{k}': ('unresolved' if k == 'status' else '') for p in REFS for k in ('status', 'idx', 'aa')}))

    # readout
    ro = {'n_controls': len(ctrl), 'families_taken': len(take), 'cutoff_A': CUT}
    for pdb in REFS:
        okr = [r for r in out_rows if r[f'{pdb}_status'] == 'ok']
        acid = sum(r[f'{pdb}_aa'] in 'DE' for r in okr)
        ro[pdb] = dict(resolved=len(okr), acidic=acid, frac_acidic=round(acid / len(okr), 3) if okr else None,
                       aa_counts=dict(sorted(((a, sum(r[f'{pdb}_aa'] == a for r in okr)) for a in set(r[f'{pdb}_aa'] for r in okr)),
                                             key=lambda x: -x[1])),
                       same_as_mafft=sum(int(r[f'{pdb}_idx']) == int(r['mafft106']) for r in okr),
                       status_counts={s: sum(r[f'{pdb}_status'] == s for r in out_rows) for s in sorted({r[f'{pdb}_status'] for r in out_rows})})
    fr = [ro[p]['frac_acidic'] for p in REFS]
    if all(x is None for x in fr): ro['decision'] = 'undetermined (no family passed the sanity check)'
    elif all(x is not None and x >= 0.5 for x in fr): ro['decision'] = 'discrepancy stands'
    elif all(x is not None and x <= 0.2 for x in fr): ro['decision'] = 'alignment artifact'
    else: ro['decision'] = 'partial'

    # exploratory P4 re-read at structural positions (existing fast-pass scores)
    from analyze_full import certainty, genus_median  # noqa
    from build_panel import irg_keys  # noqa
    from scipy.stats import mannwhitneyu
    genes = {g['name']: g for g in csv.DictReader(open('data/windows_full/genes.tsv'), delimiter='\t')}
    fp = np.load('results/full/merged/fastpass.npz')
    ki = irg_keys('data/align/full_irg.aln')
    gi = defaultdict(list)
    for nm, g in genes.items():
        if g['role'] != 'IRG': continue
        k = [i for i, (lab, _) in ki.get(g['protein_id'], {}).items() if lab == 'res106']
        if k: gi[g['genus']].append(certainty(fp, g)[1][k[0]])
    xi = {k: float(np.mean(v)) for k, v in gi.items()}
    for pdb in REFS:
        gc = defaultdict(list)
        for r in out_rows:
            if r[f'{pdb}_status'] == 'ok':
                gc[r['genus']].append(certainty(fp, genes[r['name']])[1][int(r[f'{pdb}_idx'])])
        xc = {k: float(np.mean(v)) for k, v in gc.items()}
        ro[f'P4_reread_{pdb}'] = dict(irg_genera=len(xi), ctrl_genera=len(xc), irg_median=float(np.median(list(xi.values()))),
                                      ctrl_median=float(np.median(list(xc.values()))) if xc else None,
                                      p_one_sided=float(mannwhitneyu(list(xi.values()), list(xc.values()), alternative='greater').pvalue) if len(xc) >= 3 else None)
    for name, rows in (('families.tsv', fam_rows), ('controls.tsv', out_rows)):
        keys = []
        for r in rows:
            keys += [k for k in r if k not in keys]
        with open(R / name, 'w') as fh:
            w = csv.DictWriter(fh, keys, delimiter='\t'); w.writeheader(); w.writerows(rows)
    json.dump(ro, open(R / 'readout.json', 'w'), indent=1)
    print(json.dumps(ro, indent=1))


if __name__ == '__main__':
    main()
