"""Decoy-based calibration of the identification evidence classes.

From a solve on a decoy-augmented annotation (decoy transcript ids start with DECOY), compares
decoy and genuine annotated candidates in the identification layer: per evidence class (unique-read
bins; positional-only support), the fraction of candidates with LRT > Δ. Decoys are unexpressed by
construction, so these fractions are empirical false-identification rates; recommends, at level
--alpha, the minimum unique-read count for identified calls and whether positional-only support is
admissible in this dataset.

Usage: uv run python decoy_calibration.py --identify solve.identify.tsv [--panel panel.tsv] \
         --lambda 8 --prior g0 [--alpha 0.05] --out calibration.tsv
"""

import argparse

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--identify", required=True)
    ap.add_argument("--panel")
    ap.add_argument("--lambda", dest="lam", type=float, default=8)
    ap.add_argument("--prior", default="g0")
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--kinds", help="decoy_ids.tsv (transcript, kind) for a per-kind breakdown")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pd.set_option("display.width", 250)
    d = pd.read_csv(a.identify, sep="\t")
    d = d[(d["lambda"] == a.lam) & (d.prior == a.prior) & (d.annotated_id != ".") & (~d.over_cap)]
    if a.panel:
        panel = set(pd.read_csv(a.panel, sep="\t").locus)
        d = d[d.locus.isin(panel)]
    d["decoy"] = d.annotated_id.str.startswith("DECOY")
    d["pass"] = d.lrt > d.delta
    d["ubin"] = pd.cut(d.n_unique, [-1, 0, 1, 2, 4, 9, 1e9], labels=["0", "1", "2", "3-4", "5-9", ">=10"])
    kinds = pd.read_csv(a.kinds, sep="\t").set_index("transcript")["kind"] if a.kinds else None
    if kinds is not None:
        d["kind"] = d.annotated_id.map(kinds).fillna("genuine")
    rows = []
    print(f"annotated candidates with reads: genuine {(~d.decoy).sum()}, decoy {d.decoy.sum()}")
    g = d.groupby(["decoy", "ubin"], observed=True).agg(n=("pass", "size"), pass_rate=("pass", "mean"), lrt_med=("lrt", "median")).reset_index()
    print(g.round(3).to_string(index=False))
    for _, r in g.iterrows():
        rows.append(dict(group="decoy" if r.decoy else "genuine", ubin=r.ubin, n=r.n, pass_rate=r.pass_rate, lrt_med=r.lrt_med))
    if kinds is not None:
        gk = d[d.decoy].groupby(["kind", "ubin"], observed=True).agg(n=("pass", "size"), pass_rate=("pass", "mean")).reset_index()
        print(gk.round(3).to_string(index=False))
    dec = d[d.decoy]
    # Positional-only false rate: decoys with no unique read whose LRT exceeds Δ.
    pos = dec[dec.n_unique == 0]
    pos_rate = pos["pass"].mean() if len(pos) else np.nan
    # Discrete evidence: smallest unique-read count u such that decoys with n_unique >= u pass at rate <= alpha.
    rec_u = None
    for u in [1, 2, 3, 5, 10]:
        sub = dec[dec.n_unique >= u]
        rate = sub["pass"].mean() if len(sub) else 0.0
        rows.append(dict(group="decoy", ubin=f">={u}", n=len(sub), pass_rate=rate, lrt_med=sub.lrt.median() if len(sub) else np.nan))
        if rec_u is None and rate <= a.alpha:
            rec_u = u
    # Decoy-estimated FDR of the identified set: decoys passing / all passing with >= u unique reads,
    # scaled by the ratio of genuine to decoy candidates (target-decoy style).
    for u in [1, 2, 3]:
        tp = ((~d.decoy) & (d.n_unique >= u) & d["pass"]).sum()
        fp = (d.decoy & (d.n_unique >= u) & d["pass"]).sum()
        rows.append(dict(group="fdr_estimate", ubin=f">={u}", n=int(tp + fp), pass_rate=fp / max(tp, 1), lrt_med=np.nan))
    print(f"positional-only decoy pass rate {pos_rate:.3f} (n={len(pos)}); recommended min_unique {rec_u}; admit positional-only: {pos_rate <= a.alpha}")
    df = pd.DataFrame(rows)
    df.to_csv(a.out, sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
