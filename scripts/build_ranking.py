#!/usr/bin/env python
"""Ranked IRG loci and wet-lab shortlist (amendment A10, docs/deliverables_2026-12-22_ranking.md).

Per-locus defense and mobile fractions are recomputed from the raw Experiment 2a tool outputs with the
same rules as analyze_exp2a.py, and checked against results/exp2a/exp2a_loci_scores.tsv. "Distinct
systems" merges a DefenseFinder system and a PADLOC system that share a gene (the two tools often call
the same restriction-modification system), so one system is not counted twice.

Inputs: results/exp2a (loci.tsv, genes_in_windows.tsv, df/, padloc/, genomad/, exp2a_loci_scores.tsv),
the V. parahaemolyticus run (same layout), data/full_sets/irg.tsv, data/hosts (GTDB r232 metadata subset,
NCBI Datasets reports). Writes results/ranking/{ranked_irg_loci.tsv, shortlist.tsv, ranking.json}.
"""
import argparse, csv, glob, json, os, re
from collections import defaultdict
from pathlib import Path

COLLECTIONS = ('ATCC DSMZ DSM JCM NBRC LMG NCTC CCUG CIP KCTC NCIMB NRRL CECT VKM BCRC CGMCC MCCC KACC '
               'ICMP NCCB PCC CCAP UTEX IAM IFO NIES BCCM CCM CFBP').split()
COLL_RE = re.compile(r'(?<![A-Za-z])(' + '|'.join(COLLECTIONS) + r')(?![A-Za-z])[\s:_-]*(?:[A-Z]{1,2}[\s-]?)?\d+(?:\.\d+)*')
NEVER = ('derived from metagenome', 'derived from environmental sample', 'derived from single cell')


def score_dir(R):
    """Per-locus scores for every window in an exp2a-layout dir (same rules as analyze_exp2a.py)."""
    R = Path(R)
    loci = list(csv.DictReader(open(R / 'loci.tsv'), delimiter='\t'))
    gpos = {r['gene']: (int(r['start1']), int(r['end'])) for r in csv.DictReader(open(R / 'genes_in_windows.tsv'), delimiter='\t')}
    df_genes, pl_genes, systems = set(), set(), defaultdict(list)  # systems[locus] = [(name, set(genes))]
    names = defaultdict(set)
    for d in glob.glob(str(R / 'df' / 'L*')):
        if not os.path.isdir(d): continue
        lid = os.path.basename(d); by = defaultdict(set); nm = {}
        for f in glob.glob(f'{d}/*defense_finder_genes.tsv'):
            for r in csv.DictReader(open(f), delimiter='\t'):
                df_genes.add(r['hit_id']); by[r['sys_id']].add(r['hit_id'])
                nm[r['sys_id']] = r.get('type') or r.get('model_fqn', '').split('/')[-2]
        for k, g in by.items():
            systems[lid].append((nm[k], g)); names[lid].add(nm[k])
    for d in glob.glob(str(R / 'padloc' / 'L*')):
        if not os.path.isdir(d): continue
        lid = os.path.basename(d); by = defaultdict(set); nm = {}
        for f in glob.glob(f'{d}/*_padloc.csv'):
            for r in csv.DictReader(open(f)):
                if r['system'] == 'DMS_other': continue
                pl_genes.add(r['target.name']); by[r['system.number']].add(r['target.name']); nm[r['system.number']] = r['system']
        for k, g in by.items():
            systems[lid].append((nm[k], g)); names[lid].add(nm[k])
    prov, whole = defaultdict(list), set()
    for f in glob.glob(str(R / 'genomad' / '*_summary' / '*_virus_summary.tsv')):
        for r in csv.DictReader(open(f), delimiter='\t'):
            n = r['seq_name']
            if '|provirus' in n:
                s, e = r['coordinates'].split('-'); prov[n.split('|')[0]].append((int(s), int(e)))
            else:
                whole.add(n)
    for f in glob.glob(str(R / 'genomad' / '*_summary' / '*_plasmid_summary.tsv')):
        for r in csv.DictReader(open(f), delimiter='\t'):
            whole.add(r['seq_name'].split('|')[0])

    def mobile(lid, g):
        if lid in whole: return True
        s, e = gpos[g]; mid = (s + e) / 2
        return any(x0 <= mid <= x1 for x0, x1 in prov.get(lid, []))

    out = {}
    for L in loci:
        nb = [x for x in L['neighbors'].split(',') if x]
        if not nb: continue
        lid = L['locus']; nbs = set(nb)
        # distinct systems touching the neighbourhood, merging cross-tool calls that share a gene
        groups = [set(g) for _, g in systems.get(lid, []) if g & nbs]
        merged = []
        for g in groups:
            hit = [m for m in merged if m & g]
            for m in hit: merged.remove(m); g |= m
            merged.append(g)
        sys_names = sorted({n for n, g in systems.get(lid, []) if g & nbs})
        out[lid] = dict(locus=lid, assembly=L['assembly'], genus=L['genus'], kind=L['kind'], name=L['focal_name'],
                        contig=L['contig'], contig_len=int(L['contig_len']), n_neigh=len(nb),
                        defense=sum(g in df_genes or g in pl_genes for g in nb) / len(nb),
                        mobile=sum(mobile(lid, g) for g in nb) / len(nb),
                        n_systems=len(merged), systems=';'.join(sys_names),
                        systems_all=';'.join(sorted(names.get(lid, set()))))
    return out


def host_status(gt, rep):
    """Lab status per A10a. gt = GTDB metadata row, rep = NCBI Datasets report."""
    ai = rep.get('assembly_info', {})
    cat = (gt.get('ncbi_genome_category') or '').strip()
    notes = [n.lower() for n in ai.get('genome_notes', [])]
    if cat in NEVER or any(n in NEVER for n in notes):
        return 'never grown', ''
    attrs = {a.get('name'): a.get('value', '') for a in ai.get('biosample', {}).get('attributes', [])}
    texts = [attrs.get(k, '') for k in ('culture_collection', 'strain', 'type-material', 'type_strain', 'culture_or_strain_id')]
    texts += [gt.get('ncbi_strain_identifiers') or '', rep.get('organism', {}).get('infraspecific_names', {}).get('strain', '')]
    ids = sorted({re.sub(r'[\s:_-]+', ' ', m.group(0).strip()) for t in texts for m in COLL_RE.finditer(t or '')})
    is_type = gt.get('ncbi_type_material_designation', 'na') not in ('', 'na', 'none') or 'type_material' in rep
    if is_type or ids:
        return 'can be ordered', '; '.join((['type material'] if is_type else []) + ([', '.join(ids)] if ids else []))
    return 'isolated, not in a public collection', ''


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--exp2a', default='results/exp2a'); ap.add_argument('--vpara', required=True)
    ap.add_argument('--out', default='results/ranking')
    a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    main_scores = score_dir(a.exp2a)
    # check against the committed 2a readout
    ref = {r['locus']: r for r in csv.DictReader(open(Path(a.exp2a) / 'exp2a_loci_scores.tsv'), delimiter='\t')}
    bad = [l for l, r in ref.items() if abs(float(r['defense']) - main_scores[l]['defense']) > 1e-9
           or abs(float(r['mobile']) - main_scores[l]['mobile']) > 1e-9]
    assert not bad, f'recomputed scores differ from exp2a_loci_scores.tsv: {bad[:5]}'
    irg = {l: s for l, s in main_scores.items() if s['kind'] == 'IRG'}
    for l in irg:
        irg[l]['irg_type'] = {'D': 'Asp', 'E': 'Glu'}.get(ref[l]['irg_type'], ref[l]['irg_type'])
        irg[l]['in_scored_set'] = True
    vp = {l: s for l, s in score_dir(a.vpara).items() if s['kind'] == 'IRG'}
    assert len(vp) == 1, vp
    for l, s in vp.items():
        s['locus'] = 'VPARA'; s['irg_type'] = 'Glu'  # E56 at Irga6 106 (pilot readout)
        s['in_scored_set'] = False; irg['VPARA'] = s

    # gene completeness and coordinates
    genes = {}
    for r in csv.DictReader(open('data/full_sets/irg.tsv'), delimiter='\t'):
        nm = f"{r['genome'][3:]}|{r['prot'].split('|')[-1]}|IRG"
        genes[nm] = dict(complete=r['partial'] == '00', coords=f"{r['contig']}:{r['start']}-{r['end']}({r['strand']})",
                         species_gtdb=r['species'], length=int(r['length']))
    vg = next(csv.DictReader(open('data/hosts/vpara_genes.tsv'), delimiter='\t'))
    genes[vg['name']] = dict(complete=vg['translation_ok'] == 'True', length=int(vg['prot_len']),
                             coords=f"{vg['contig']}:{int(vg['start0']) + 1}-{vg['end']}({vg['strand']}) {vg['protein_id']}",
                             species_gtdb='')

    gt = {}
    for r in csv.DictReader(open('data/hosts/gtdb_meta_r232_subset.tsv'), delimiter='\t'):
        gt[re.sub(r'^(RS_|GB_)', '', r['accession'])] = r
    reps = {}
    for l in open('data/hosts/ncbi_reports.jsonl'):
        x = json.loads(l); reps[x['query']] = x['report']

    rows = []
    for l, s in irg.items():
        g = genes[s['name']]; m = gt[s['assembly']]; rep = reps[s['assembly']]
        status, evidence = host_status(m, rep)
        sp = (m['gtdb_taxonomy'].split('s__')[-1] if m.get('gtdb_taxonomy') else g['species_gtdb'])
        org = rep.get('organism', {})
        strain = org.get('infraspecific_names', {}).get('strain') or org.get('infraspecific_names', {}).get('isolate', '')
        rows.append(dict(locus=l, assembly=s['assembly'], genus=s['genus'], gtdb_species=sp,
                         ncbi_organism=org.get('organism_name', m.get('ncbi_organism_name', '')), strain=strain,
                         irg_type=s['irg_type'], gene_complete=g['complete'], protein_len=g['length'], irg_coords=g['coords'],
                         defense=round(s['defense'], 4), n_systems=s['n_systems'], systems=s['systems'],
                         mobile=round(s['mobile'], 4), n_neigh=s['n_neigh'], contig_len=s['contig_len'],
                         lab_status=status, collection_evidence=evidence, in_scored_set=s['in_scored_set']))
    rows.sort(key=lambda r: (-r['defense'], -r['n_systems'], -r['mobile'], r['n_neigh'] != 20, r['locus']))
    for i, r in enumerate(rows, 1): r['rank'] = i
    cols = ['rank'] + [k for k in rows[0] if k != 'rank']
    with open(out / 'ranked_irg_loci.tsv', 'w') as f:
        w = csv.DictWriter(f, cols, delimiter='\t'); w.writeheader(); w.writerows(rows)

    # shortlist (A10b)
    short, seen = [], set()
    for r in rows:
        if r['locus'] == 'VPARA': continue
        if r['defense'] > 0 and r['lab_status'] == 'can be ordered' and r['gene_complete'] and r['genus'] not in seen:
            short.append(dict(r, why='rules 1-5')); seen.add(r['genus'])
        if len(short) == 5: break
    if len(short) < 5:
        for r in rows:
            if r['locus'] == 'VPARA' or r['genus'] in seen: continue
            if r['defense'] > 0 and r['lab_status'] == 'isolated, not in a public collection' and r['gene_complete']:
                short.append(dict(r, why='fallback: isolated, not in a public collection')); seen.add(r['genus'])
            if len(short) == 5: break
    vrow = next(r for r in rows if r['locus'] == 'VPARA')
    short.append(dict(vrow, why='named in the plan (rule 6)'))
    with open(out / 'shortlist.tsv', 'w') as f:
        w = csv.DictWriter(f, cols + ['why'], delimiter='\t'); w.writeheader(); w.writerows(short)

    scored = [r for r in rows if r['in_scored_set']]
    summ = dict(n_loci=len(rows), n_scored=len(scored),
                lab_status={k: sum(r['lab_status'] == k for r in scored) for k in ('can be ordered', 'isolated, not in a public collection', 'never grown')},
                with_defense=sum(r['defense'] > 0 for r in scored),
                with_defense_orderable=sum(r['defense'] > 0 and r['lab_status'] == 'can be ordered' for r in scored),
                with_defense_orderable_complete=sum(r['defense'] > 0 and r['lab_status'] == 'can be ordered' and r['gene_complete'] for r in scored),
                genera_with_defense_orderable_complete=len({r['genus'] for r in scored if r['defense'] > 0 and r['lab_status'] == 'can be ordered' and r['gene_complete']}),
                vpara={k: vrow[k] for k in ('rank', 'defense', 'n_systems', 'systems', 'mobile', 'n_neigh', 'lab_status', 'collection_evidence')},
                shortlist=[{k: r[k] for k in ('rank', 'genus', 'gtdb_species', 'ncbi_organism', 'strain', 'irg_type', 'defense', 'n_systems',
                                              'systems', 'mobile', 'lab_status', 'collection_evidence', 'why')} for r in short])
    json.dump(summ, open(out / 'ranking.json', 'w'), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == '__main__':
    main()
