#!/usr/bin/env python
"""Install check: the Evo 2 BRCA1 zero-shot notebook, reproduced outside Jupyter.

Same windows (8,192 nt), same scoring call (score_sequences, mean log-likelihood,
forward strand only), same delta (variant minus its reference window), same AUROC
(LOF vs FUNC/INT, higher = -delta). The notebook prints 0.73 for evo2_1b_base.
"""
import argparse, json, time
import numpy as np


def auroc(y, s):
    y = np.asarray(y, bool); s = np.asarray(s, float)
    order = np.argsort(s, kind='mergesort'); r = np.empty(len(s)); r[order] = np.arange(1, len(s) + 1)
    # average ranks for ties
    _, inv, cnt = np.unique(s, return_inverse=True, return_counts=True)
    sums = np.bincount(inv, weights=r); r = (sums / cnt)[inv]
    n1, n0 = y.sum(), (~y).sum()
    return (r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--inputs', required=True)
    ap.add_argument('--model', required=True)
    ap.add_argument('--batch', type=int, default=1)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    from evo2.models import Evo2
    refs, vars_ = [], []
    for line in open(a.inputs):
        d = json.loads(line)
        (refs if d['kind'] == 'ref' else vars_).append(d)
    model = Evo2(a.model)
    t0 = time.time()
    rs = model.score_sequences([d['seq'] for d in refs], batch_size=a.batch)
    vs = model.score_sequences([d['seq'] for d in vars_], batch_size=a.batch)
    dt = time.time() - t0
    rs = np.array(rs); vs = np.array(vs)
    delta = vs - rs[[d['ref_i'] for d in vars_]]
    y = [d['lof'] for d in vars_]
    au = auroc(y, -delta)
    nt = 8192 * (len(refs) + len(vars_))
    res = dict(model=a.model, batch=a.batch, n_ref=len(refs), n_var=len(vars_), n_lof=int(sum(y)),
               auroc=float(au), auroc_2dp=f'{au:.2}', notebook_value_1b='0.73',
               seconds=dt, nt_per_s=nt / dt)
    print(json.dumps(res))
    json.dump(res, open(a.out + '.json', 'w'), indent=1)
    np.savez(a.out + '.npz', ref_scores=rs, var_scores=vs, delta=delta, lof=np.array(y))


if __name__ == '__main__':
    main()
