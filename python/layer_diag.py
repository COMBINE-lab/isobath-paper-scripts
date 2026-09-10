"""Diagnostics of the identification layer against per-read truth on a locus panel.

Joins solve.identify.tsv (one row per candidate per λ/prior) with the truth (truthcheck.tsv gives
the locus of every truth transcript and whether its path is in the graph) and the evaluation's
per-truth table, and reports:
  * known truth in the panel: tier / LRT / unique-read distributions for recovered vs missed;
  * identified annotated candidates that are not expressed (false known calls);
  * novel calls by category (fragment of an annotated chain / novel combination / novel junction).

Usage: uv run python layer_diag.py --identify solve.identify.tsv --truthcheck truthcheck.tsv \
          --per-truth eval.per_truth.tsv --panel panel_heldout.tsv --lambda 8 --prior g0 [--method spank-id]
"""

import argparse

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--identify", required=True)
    ap.add_argument("--truthcheck", required=True)
    ap.add_argument("--per-truth", required=True)
    ap.add_argument("--panel", required=True)
    ap.add_argument("--lambda", dest="lam", type=float, default=8)
    ap.add_argument("--prior", default="g0")
    ap.add_argument("--method", help="method name in per-truth to define recovered (default: first containing '-id')")
    ap.add_argument("--out")
    a = ap.parse_args()
    pd.set_option("display.width", 250)
    panel = set(pd.read_csv(a.panel, sep="\t").locus)
    idf = pd.read_csv(a.identify, sep="\t")
    idf = idf[(idf["lambda"] == a.lam) & (idf.prior == a.prior) & idf.locus.isin(panel)].copy()
    tc = pd.read_csv(a.truthcheck, sep="\t")
    tc = tc[tc.locus.isin(panel)]
    pt = pd.read_csv(a.per_truth, sep="\t")
    method = a.method or [m for m in pt.method.unique() if m.endswith("-id")][0]
    pt = pt[pt.method == method].set_index("transcript")
    expressed = set(tc.transcript)
    known_truth = {t for t in expressed if not t.startswith("ENSMUST")}

    ann = idf[idf.annotated_id != "."].copy()
    ann["expressed"] = ann.annotated_id.isin(expressed)
    ann["called"] = ann.tier.isin(["identified", "representative"])
    print(f"== annotated candidates in panel loci (lambda {a.lam} {a.prior}; method {method}): {len(ann)}")
    print(ann.groupby(["expressed", "tier"]).size().unstack(fill_value=0))
    for e in [True, False]:
        sub = ann[ann.expressed == e]
        print(f"-- expressed={e}: lrt quantiles", sub.lrt.quantile([.1, .25, .5, .75, .9]).round(1).tolist(), "n_unique quantiles", sub.n_unique.quantile([.1, .25, .5, .75, .9]).round(0).tolist())
    # Threshold curve over LRT (annotated candidates only): precision/recall of known calls.
    print("-- known-call precision / recall as a function of an LRT threshold (annotated candidates):")
    for thr in [0, 1, 2, 3, 5, 8, 12, 20]:
        c = ann[ann.lrt > thr]
        print(f"   lrt>{thr:>3}: calls {len(c):5d} prec {c.expressed.mean():.3f} recall {c.expressed.sum() / max(len(known_truth & set(pt.index)), 1):.3f}")
    print("-- by n_unique (annotated candidates): precision of 'identified'")
    ann["ubin"] = pd.cut(ann.n_unique, [-1, 0, 1, 2, 4, 9, 19, 1e9], labels=["0", "1", "2", "3-4", "5-9", "10-19", ">=20"])
    print(ann[ann.tier == "identified"].groupby("ubin", observed=True).expressed.agg(["size", "mean"]).round(3).to_string())
    print(ann.groupby("ubin", observed=True).apply(lambda d: pd.Series(dict(n=len(d), expressed=d.expressed.mean(), identified=(d.tier == "identified").mean()))).round(3).to_string())

    # Known truth in the panel: hits vs misses.
    kt = tc[tc.transcript.isin(known_truth) & tc.transcript.isin(pt.index)].copy()
    kt["recovered"] = kt.transcript.map(pt.recovered_ic)
    kt = kt.merge(ann[["annotated_id", "tier", "lrt", "n_unique", "n_compatible", "excluded", "over_cap"]], left_on="transcript", right_on="annotated_id", how="left")
    kt["cand"] = kt.tier.notna()
    print(f"== known truth in panel: {len(kt)}; recovered {kt.recovered.mean():.3f}")
    print(kt.groupby(["recovered", "in_graph", "cand"]).size())
    miss = kt[~kt.recovered & kt.cand]
    print("-- missed but candidate: tier counts", miss.tier.value_counts().to_dict())
    print("   lrt quantiles", miss.lrt.quantile([.1, .25, .5, .75, .9]).round(2).tolist(), "n_unique", miss.n_unique.quantile([.1, .25, .5, .75, .9]).round(0).tolist(), "n_compatible", miss.n_compatible.quantile([.1, .5, .9]).round(0).tolist())

    # Novel calls.
    nov = idf[(idf.annotated_id == ".") & idf.tier.isin(["identified", "representative"])].copy()
    print(f"== novel calls: {len(nov)}; novel_junctions>0: {(nov.novel_junctions > 0).sum()}; novel_ends>0: {(nov.novel_ends > 0).sum()}; unconfirmed_ends>0: {(nov.unconfirmed_ends > 0).sum()}")
    print(nov.groupby([nov.novel_junctions > 0, nov.novel_ends > 0]).size())
    if a.out:
        kt.to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
