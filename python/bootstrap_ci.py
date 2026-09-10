"""Confidence intervals for accuracy differences, by resampling loci.

A single evaluation gives one number per method, which says nothing about how much of a difference
between two methods is sampling variability. Loci are the natural independent unit here: transcripts
within a locus compete for the same reads, so resampling transcripts would understate the variance.
This script resamples loci with replacement, recomputes precision, recall and F1 for every method on
each resample, and reports percentile intervals for each method and for the difference against a
reference method.

Inputs are the per-truth and per-prediction tables written by `eval_gtf.py --per-pred`.

Usage: uv run python bootstrap_ci.py --per-truth eval.per_truth.tsv --per-pred eval.per_pred.tsv \
         --reference bambu [--metric intron_chain] [--n 2000] --out ci.tsv
"""

import argparse

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-truth", required=True)
    ap.add_argument("--per-pred", required=True)
    ap.add_argument("--reference", help="method to compare the others against")
    ap.add_argument("--methods", nargs="*", help="restrict to these methods")
    ap.add_argument("--full", action="store_true", help="score full matches (ends within tolerance) instead of intron chains")
    ap.add_argument("--n", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pd.set_option("display.width", 250)
    col = "recovered_full" if a.full else "recovered_ic"
    pcol = "matched_full" if a.full else "matched_ic"

    t = pd.read_csv(a.per_truth, sep="\t")
    p = pd.read_csv(a.per_pred, sep="\t")
    if a.methods:
        t = t[t.method.isin(a.methods)]
        p = p[p.method.isin(a.methods)]
    methods = sorted(set(t.method) & set(p.method))
    units = sorted(set(t.unit) | set(p.unit))
    idx = {u: i for i, u in enumerate(units)}
    n_units = len(units)

    # Per method, per unit: recovered truth, total truth, matched predictions, total predictions.
    tt = t.assign(u=t.unit.map(idx)).groupby(["method", "u"]).agg(rec=(col, "sum"), tot=(col, "size"))
    pp = p.assign(u=p.unit.map(idx)).groupby(["method", "u"]).agg(hit=(pcol, "sum"), npred=(pcol, "size"))
    arr = {}
    for m in methods:
        v = np.zeros((n_units, 4))
        if m in tt.index.get_level_values(0):
            s = tt.loc[m]
            v[s.index.values, 0] = s.rec.values
            v[s.index.values, 1] = s.tot.values
        if m in pp.index.get_level_values(0):
            s = pp.loc[m]
            v[s.index.values, 2] = s.hit.values
            v[s.index.values, 3] = s.npred.values
        arr[m] = v

    rng = np.random.default_rng(a.seed)
    draws = rng.integers(0, n_units, size=(a.n, n_units))
    stat = {m: np.zeros((a.n, 3)) for m in methods}
    for b in range(a.n):
        w = np.bincount(draws[b], minlength=n_units).astype(float)
        for m in methods:
            v = arr[m]
            rec, tot, hit, npred = (w @ v)
            prec = hit / npred if npred else 0.0
            recall = rec / tot if tot else 0.0
            f1 = 2 * prec * recall / (prec + recall) if prec + recall else 0.0
            stat[m][b] = (prec, recall, f1)

    rows = []
    for m in methods:
        v = arr[m]
        rec, tot, hit, npred = v.sum(axis=0)
        prec, recall = hit / npred, rec / tot
        point = dict(precision=prec, recall=recall, f1=2 * prec * recall / (prec + recall))
        r = dict(method=m, n_units=n_units)
        for k, j in [("precision", 0), ("recall", 1), ("f1", 2)]:
            lo, hi = np.percentile(stat[m][:, j], [2.5, 97.5])
            r[k] = point[k]
            r[f"{k}_lo"], r[f"{k}_hi"] = lo, hi
        rows.append(r)
    out = pd.DataFrame(rows).sort_values("f1", ascending=False)
    print(out.round(4).to_string(index=False))

    if a.reference and a.reference in methods:
        diffs = []
        for m in methods:
            if m == a.reference:
                continue
            d = stat[m][:, 2] - stat[a.reference][:, 2]
            lo, hi = np.percentile(d, [2.5, 97.5])
            point = out.set_index("method").f1[m] - out.set_index("method").f1[a.reference]
            diffs.append(dict(method=m, reference=a.reference, delta_f1=point, lo=lo, hi=hi,
                              p_worse=float((d <= 0).mean()), significant=bool(lo > 0 or hi < 0)))
        dd = pd.DataFrame(diffs).sort_values("delta_f1", ascending=False)
        print(f"\nF1 difference against {a.reference} (95% percentile interval over resampled loci):")
        print(dd.round(4).to_string(index=False))
        dd.to_csv(a.out.replace(".tsv", "") + ".diff.tsv", sep="\t", index=False, float_format="%.4f")
    out.to_csv(a.out, sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
