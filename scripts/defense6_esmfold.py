"""A18 S: ESMFold (facebook/esmfold_v1, HF transformers) on data/defense6/fold_in.faa. Resumable.
Usage: python -I scripts/defense6_esmfold.py IN.faa OUTDIR"""
import sys, time
from pathlib import Path
import torch
from transformers import EsmForProteinFolding

inp, out = sys.argv[1], Path(sys.argv[2]); (out / 'pdb').mkdir(parents=True, exist_ok=True)
seqs, k = {}, None
for l in open(inp):
    if l.startswith('>'): k = l[1:].strip(); seqs[k] = ''
    else: seqs[k] += l.strip()
torch.backends.cuda.matmul.allow_tf32 = True
m = EsmForProteinFolding.from_pretrained('facebook/esmfold_v1', low_cpu_mem_usage=True).cuda().eval()
m.esm = m.esm.half()
log = open(out / 'plddt.tsv', 'a')
for i, (k, s) in enumerate(seqs.items()):
    f = out / 'pdb' / (k.replace('|', '__') + '.pdb')
    if f.exists(): continue
    m.trunk.set_chunk_size(64 if len(s) > 700 else None)
    t = time.time()
    with torch.no_grad():
        o = m.infer(s)
    pdb = m.output_to_pdb(o)[0]
    f.write_text(pdb)
    b = [float(l[60:66]) for l in pdb.splitlines() if l.startswith('ATOM') and l[12:16].strip() == 'CA']
    mp = sum(b) / len(b); mp = mp * 100 if mp <= 1 else mp
    log.write(f'{k}\t{len(s)}\t{mp:.2f}\t{float(o["ptm"]):.3f}\t{time.time() - t:.1f}\n'); log.flush()
    if i % 20 == 0: print(i, k, len(s), round(mp, 1), round(time.time() - t, 1), flush=True)
print('done', len(seqs))
