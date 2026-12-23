"""A17: DefensePredictor on the 217 IRG genomes, in three steps so the GPU is used only for ESM2 embeddings.
  prep    (CPU): GFF3 = pyrodigal CDS (ID = Stage 1 gene id) + embedded NCBI assembly; protein FASTA via the package's GFF reader
  embed   (GPU): package's get_representations() on all proteins; saved per genome
  predict (CPU): package's defense_predictor(gff=..., rep_df=...) per genome
Usage: python defense4_dp.py {prep|embed|predict} --o OUT [--genomes DIR] [--d DEFENSE2_DIR] [--jobs N]"""
import argparse, glob, os, sys, tempfile
from pathlib import Path
from multiprocessing import Pool


def prep_one(args):
    asm, d2, genomes, o = args
    out_gff = o / 'gff' / f'{asm}.gff'; out_faa = o / 'faa' / f'{asm}.faa'
    if out_faa.exists() and out_faa.stat().st_size > 0: return asm, 'skip'
    fna = list((Path(genomes) / asm).glob('GC[AF]_*_genomic.fna'))
    if len(fna) != 1: return asm, f'fna {len(fna)}'
    with open(out_gff, 'w') as fh:
        for l in open(d2 / 'prot' / f'{asm}.gff'): fh.write(l)
        fh.write('##FASTA\n')
        for l in open(fna[0]): fh.write(l.split()[0] + '\n' if l.startswith('>') else l)
    from defense_predictor import gff as _gff
    with tempfile.TemporaryDirectory() as td:
        feature_df, cds_seq_df, len_df, faa_path = _gff.prepare_inputs(str(out_gff), td)
        import shutil; shutil.copy(faa_path, out_faa)
    return asm, 'ok'


def predict_one(args):
    asm, o = args
    out = o / 'pred' / f'{asm}.csv'
    if out.exists() and out.stat().st_size > 0: return asm, 'skip'
    import numpy as np, pandas as pd
    import defense_predictor as dfp
    ids = [l.strip() for l in open(o / 'emb' / f'{asm}.ids')]
    rep = pd.DataFrame(np.load(o / 'emb' / f'{asm}.npy'), index=ids, columns=[f'ft{i + 1}' for i in range(640)])
    out_df, _ = dfp.defense_predictor(gff=str(o / 'gff' / f'{asm}.gff'), rep_df=rep)
    out_df[['protein_context_id', 'product_accession', 'genomic_accession', 'start', 'end', 'strand',
            'mean_log_odds', 'sd_log_odds', 'min_log_odds', 'max_log_odds']].to_csv(out, index=False)
    return asm, 'ok'


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('step'); ap.add_argument('--o', required=True)
    ap.add_argument('--genomes'); ap.add_argument('--d'); ap.add_argument('--jobs', type=int, default=8)
    a = ap.parse_args(); o = Path(a.o)
    for sub in ('gff', 'faa', 'emb', 'pred'): (o / sub).mkdir(parents=True, exist_ok=True)
    if a.step == 'prep':
        d2 = Path(a.d); asms = sorted(Path(p).stem for p in glob.glob(str(d2 / 'prot' / '*.gff')))
        with Pool(a.jobs) as pool:
            res = pool.map(prep_one, [(x, d2, a.genomes, o) for x in asms])
        bad = [r for r in res if r[1] not in ('ok', 'skip')]
        print(f'prep: {len(res)} genomes, problems: {bad}')
        with open(o / 'all.faa', 'w') as fh:
            for x in asms:
                for l in open(o / 'faa' / f'{x}.faa'):
                    fh.write(f'>{x}::{l[1:].split()[0]}\n' if l.startswith('>') else l)
        print('PREP_DONE')
    elif a.step == 'embed':
        import numpy as np, torch
        from defense_predictor import core
        print('cuda', torch.cuda.is_available(), torch.cuda.get_device_name(0) if torch.cuda.is_available() else '')
        rep = core.get_representations(str(o / 'all.faa'))
        asm_of = [i.split('::', 1)[0] for i in rep.index]
        rep['asm'] = asm_of; rep['pid'] = [i.split('::', 1)[1] for i in rep.index]
        for x, df in rep.groupby('asm'):
            np.save(o / 'emb' / f'{x}.npy', df.drop(columns=['asm', 'pid']).to_numpy(dtype='float32'))
            open(o / 'emb' / f'{x}.ids', 'w').write('\n'.join(df['pid']) + '\n')
        print(f'embedded {len(rep)} proteins, {rep["asm"].nunique()} genomes'); print('EMBED_DONE')
    elif a.step == 'predict':
        asms = sorted(Path(p).stem for p in glob.glob(str(o / 'emb' / '*.npy')))
        with Pool(a.jobs) as pool:
            res = pool.map(predict_one, [(x, o) for x in asms], chunksize=1)
        print(f'predict: {len(res)} genomes, problems: {[r for r in res if r[1] not in ("ok", "skip")]}'); print('PREDICT_DONE')


if __name__ == '__main__':
    main()
