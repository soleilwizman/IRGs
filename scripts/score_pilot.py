#!/usr/bin/env python
"""Experiment 1 scorer: fast pass (per-base log-probs, both strands) and panel variants.

Log-probs are computed exactly as evo2.scoring does (log_softmax over the full vocabulary
of the logits at t-1, gathered at token t, no BOS), so a window's mean over positions
1..L-1 equals score_sequences(reduce_method='mean'). This is checked at start-up.
Window score = mean(forward mean, reverse-complement mean). Variant score = variant
window score - reference window score.
Stops with exit code 4 if the projected GPU-hours exceed --budget-gpu-h.
"""
import argparse, csv, json, sys, time
from pathlib import Path
import numpy as np
import torch

COMP = str.maketrans('ACGTacgtN', 'TGCAtgcaN')


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(p):
    out, name = {}, None
    for line in open(p):
        line = line.rstrip()
        if line.startswith('>'):
            name = line[1:]; out[name] = []
        else:
            out[name].append(line)
    return {k: ''.join(v) for k, v in out.items()}


class Scorer:
    def __init__(self, model_name):
        from evo2.models import Evo2
        self.evo = Evo2(model_name)
        self.tok = self.evo.tokenizer
        self.acgt = torch.tensor([ord(c) for c in 'ACGT'], device='cuda:0')

    def ids(self, seqs):
        return torch.stack([torch.tensor(self.tok.tokenize(s), dtype=torch.long) for s in seqs]).to('cuda:0')

    @torch.inference_mode()
    def logprobs(self, seqs, want_acgt=False):
        x = self.ids(seqs)
        logits, _ = self.evo.model(x)
        lsm = torch.log_softmax(logits, dim=-1)[:, :-1]
        lp = torch.gather(lsm, 2, x[:, 1:].unsqueeze(-1)).squeeze(-1).float().cpu().numpy()
        acgt = lsm[:, :, self.acgt].float().cpu().numpy() if want_acgt else None
        return lp, acgt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--windows', required=True)
    ap.add_argument('--variants', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--model', default='evo2_7b')
    ap.add_argument('--batch', type=int, default=8)
    ap.add_argument('--budget-gpu-h', type=float, required=True)
    ap.add_argument('--gate-after', type=int, default=40, help='batches before the cost projection')
    ap.add_argument('--fastpass', choices=['all', 'needed'], default='all',
                    help="all: every gene, saved with A/C/G/T log-probs; needed: reference scores only for genes in --variants")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    W = Path(a.windows)
    wins = read_fasta(W / 'short_8192.fa')
    genes = list(csv.DictReader(open(W / 'genes.tsv'), delimiter='\t'))
    variants = [json.loads(l) for l in open(a.variants)]
    S = Scorer(a.model)
    t_start = time.time()

    # start-up check against the library's own scoring call
    names = list(wins)[:2]
    lib = S.evo.score_sequences([wins[n] for n in names], batch_size=1)
    mine = [S.logprobs([wins[n]])[0][0].mean() for n in names]
    diff = float(np.max(np.abs(np.array(lib) - np.array(mine))))
    print(f'CHECK score_sequences vs own log-probs: max |diff| = {diff:.2e}', flush=True)
    if diff > 1e-3:
        print('own scoring does not match score_sequences; stopping'); sys.exit(3)

    # fast pass: per-base log-probs of the true base and of A/C/G/T, both strands
    variants_genes = {json.loads(l)['name'] for l in open(a.variants)}
    fp, ref_score = {}, {}
    for g in genes:
        n = g['name']; s = wins[n]
        if a.fastpass == 'needed' and n not in variants_genes:
            continue
        lpf, af = S.logprobs([s], want_acgt=a.fastpass == 'all')
        lpr, ar = S.logprobs([rc(s)], want_acgt=a.fastpass == 'all')
        if a.fastpass == 'all':
            fp[n] = dict(fwd=lpf[0], rc=lpr[0], fwd_acgt=af[0], rc_acgt=ar[0])
        ref_score[n] = (float(lpf[0].mean()), float(lpr[0].mean()))
    if a.fastpass == 'all':
        np.savez_compressed(out / 'fastpass.npz', **{f'{k}::{n}': v for n, d in fp.items() for k, v in d.items()})
    print(f'fast pass ({a.fastpass}) done: {len(ref_score)} genes, {time.time() - t_start:.0f}s', flush=True)

    # variants
    items = []
    for v in variants:
        s = wins[v['name']]; p = v['win_pos']
        assert s[p:p + 3] == v['ref_codon'], v
        vs = s[:p] + v['alt_codon'] + s[p + 3:]
        items.append((vs, rc(vs)))
    nb = (2 * len(items) + a.batch - 1) // a.batch
    flat = [x for pair in items for x in pair]
    scores = np.empty(len(flat))
    t0 = time.time()
    for b in range(nb):
        chunk = flat[b * a.batch:(b + 1) * a.batch]
        lp, _ = S.logprobs(chunk)
        scores[b * a.batch:b * a.batch + len(chunk)] = lp.mean(axis=1)
        if b + 1 == a.gate_after:
            el = time.time() - t0
            proj = (time.time() - t_start + el / (b + 1) * (nb - b - 1)) / 3600
            ntps = (b + 1) * a.batch * 8192 / el
            print(f'GATE after {b + 1}/{nb} batches: {ntps:,.0f} nt/s, projected job {proj:.2f} GPU-h '
                  f'(budget {a.budget_gpu_h})', flush=True)
            if proj > a.budget_gpu_h:
                print('projected cost over budget; stopping'); sys.exit(4)
        if (b + 1) % 200 == 0:
            print(f'{b + 1}/{nb} batches, {time.time() - t0:.0f}s', flush=True)
    el = time.time() - t0
    fw, rv = scores[0::2], scores[1::2]
    with open(out / 'variant_scores.tsv', 'w') as fh:
        cols = ['name', 'res_idx', 'label', 'irga6_pos', 'ref_codon', 'ref_aa', 'alt_aa', 'cls', 'alt_codon']
        fh.write('\t'.join(cols + ['fwd', 'rc', 'fwd_delta', 'rc_delta', 'delta']) + '\n')
        for v, f, r in zip(variants, fw, rv):
            rf, rr = ref_score[v['name']]
            fh.write('\t'.join(str(v[c]) if v[c] is not None else '' for c in cols) +
                     f'\t{f:.8g}\t{r:.8g}\t{f - rf:.6e}\t{r - rr:.6e}\t{((f - rf) + (r - rr)) / 2:.6e}\n')
    meta = dict(model=a.model, batch=a.batch, n_genes=len(genes), n_variants=len(variants),
                variant_seconds=el, nt_per_s=len(flat) * 8192 / el, total_seconds=time.time() - t_start,
                startup_check_max_abs_diff=diff, ref_scores=ref_score)
    json.dump(meta, open(out / 'run_meta.json', 'w'), indent=1)
    print(f'DONE {len(variants)} variants, {meta["nt_per_s"]:,.0f} nt/s, total {meta["total_seconds"] / 3600:.2f} h')


if __name__ == '__main__':
    main()
