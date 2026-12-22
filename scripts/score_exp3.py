#!/usr/bin/env python
"""Experiment 3 scorer: insertions and deletions, total log-likelihood.

Window total = sum of per-base log-probs over positions 1..L-1 (same log-probs as
evo2.scoring, checked at start-up). Variant score = mean over strands of
(variant total - reference total). The per-base-mean difference is also written,
for reference only (A8: the total is the planned score because length changes).
Batches hold sequences of one length. Stops with exit 4 if the projected GPU-hours
exceed --budget-gpu-h.
"""
import argparse, json, sys, time
from collections import defaultdict
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from score_pilot import Scorer, read_fasta, rc  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--panel', required=True, help='dir with windows.fa and variants.jsonl')
    ap.add_argument('--variants', default='', help='override variants file (shards)')
    ap.add_argument('--out', required=True)
    ap.add_argument('--model', default='evo2_7b')
    ap.add_argument('--batch', type=int, default=8)
    ap.add_argument('--budget-gpu-h', type=float, required=True)
    ap.add_argument('--gate-after', type=int, default=40)
    a = ap.parse_args()
    P, out = Path(a.panel), Path(a.out); out.mkdir(parents=True, exist_ok=True)
    wins = read_fasta(P / 'windows.fa')
    variants = [json.loads(l) for l in open(a.variants or P / 'variants.jsonl')]
    S = Scorer(a.model); t_start = time.time()

    names = list(wins)[:2]
    lib = S.evo.score_sequences([wins[n] for n in names], batch_size=1)
    mine = [S.logprobs([wins[n]])[0][0].mean() for n in names]
    diff = float(np.max(np.abs(np.array(lib) - np.array(mine))))
    print(f'CHECK score_sequences vs own log-probs: max |diff| = {diff:.2e}', flush=True)
    if diff > 1e-3:
        print('own scoring does not match score_sequences; stopping'); sys.exit(3)

    need = {v['name'] for v in variants}
    ref = {}
    for n in need:
        s = wins[n]
        lf, _ = S.logprobs([s]); lr, _ = S.logprobs([rc(s)])
        ref[n] = (float(lf[0].sum()), float(lr[0].sum()), float(lf[0].mean()), float(lr[0].mean()))
    print(f'reference windows done: {len(ref)}, {time.time() - t_start:.0f}s', flush=True)

    seqs = []  # (variant index, strand, sequence)
    for i, v in enumerate(variants):
        s = wins[v['name']]; p = v['win_pos']
        vs = s[:p] + v['ins'] + s[p + v['dele']:]
        assert len(vs) == len(s) + len(v['ins']) - v['dele']
        seqs.append((i, 0, vs)); seqs.append((i, 1, rc(vs)))
    by_len = defaultdict(list)
    for x in seqs:
        by_len[len(x[2])].append(x)
    batches = [grp[k:k + a.batch] for L, grp in sorted(by_len.items()) for k in range(0, len(grp), a.batch)]
    tot = np.full((len(variants), 2), np.nan); mean = np.full((len(variants), 2), np.nan)
    t0 = time.time(); nt_done = 0
    for b, chunk in enumerate(batches):
        lp, _ = S.logprobs([x[2] for x in chunk])
        for (i, st, s), row in zip(chunk, lp):
            tot[i, st] = row.sum(); mean[i, st] = row.mean()
        nt_done += sum(len(x[2]) for x in chunk)
        if b + 1 == a.gate_after:
            el = time.time() - t0
            proj = (time.time() - t_start + el / (b + 1) * (len(batches) - b - 1)) / 3600
            print(f'GATE after {b + 1}/{len(batches)} batches: {nt_done / el:,.0f} nt/s, projected job {proj:.2f} GPU-h '
                  f'(budget {a.budget_gpu_h})', flush=True)
            if proj > a.budget_gpu_h:
                print('projected cost over budget; stopping'); sys.exit(4)
        if (b + 1) % 200 == 0:
            print(f'{b + 1}/{len(batches)} batches, {time.time() - t0:.0f}s', flush=True)
    el = time.time() - t0
    assert not np.isnan(tot).any()
    cols = ['id', 'arm', 'name', 'site', 'irga6_after', 'kind', 'aa']
    with open(out / 'exp3_scores.tsv', 'w') as fh:
        fh.write('\t'.join(cols + ['fwd_total', 'rc_total', 'd_fwd_total', 'd_rc_total', 'delta_total', 'delta_mean']) + '\n')
        for v, t, m in zip(variants, tot, mean):
            rf, rr, mf, mr = ref[v['name']]
            fh.write('\t'.join(str(v[c]) for c in cols) +
                     f'\t{t[0]:.6f}\t{t[1]:.6f}\t{t[0] - rf:.6f}\t{t[1] - rr:.6f}\t{((t[0] - rf) + (t[1] - rr)) / 2:.6f}'
                     f'\t{((m[0] - mf) + (m[1] - mr)) / 2:.6e}\n')
    meta = dict(model=a.model, batch=a.batch, n_variants=len(variants), n_windows=len(ref), variant_seconds=el,
                nt_per_s=nt_done / el, total_seconds=time.time() - t_start, startup_check_max_abs_diff=diff, ref=ref)
    json.dump(meta, open(out / 'run_meta.json', 'w'), indent=1)
    print(f'DONE {len(variants)} variants, {meta["nt_per_s"]:,.0f} nt/s, total {meta["total_seconds"] / 3600:.2f} h')


if __name__ == '__main__':
    main()
