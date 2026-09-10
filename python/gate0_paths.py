"""Gate 0 path-space audit from build-loci stats and solve-loci output.

Reports the distribution of source-to-sink path counts per locus (all loci, loci with reads,
stratified by number of annotated transcripts), the fraction of loci above the enumeration cap, and
the oracle sparsity ratio |P(G)| / |selected paths| at a given λ multiplier / prior.

Usage: uv run python gate0_paths.py --stats loci.stats.tsv --paths solve.paths.tsv --loci solve.loci.tsv \
          [--lambda 1] [--prior guided] --out gate0.tsv
"""

import argparse

import numpy as np
import pandas as pd


def q(s):
    return {f"p{int(x*100)}": float(np.quantile(s, x)) for x in [0.5, 0.9, 0.95, 0.99]} | {"max": float(s.max()), "n": int(len(s))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stats", required=True)
    ap.add_argument("--paths", required=True)
    ap.add_argument("--loci", required=True)
    ap.add_argument("--lambda", dest="lam", type=float, default=1.0)
    ap.add_argument("--prior", default="guided")
    ap.add_argument("--cap", type=float, default=20000)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    st = pd.read_csv(a.stats, sep="\t")
    st["n_paths"] = pd.to_numeric(st["n_paths"], errors="coerce").fillna(float("inf"))
    rows = []
    rows.append(dict(stratum="all_loci", **q(st.n_paths)))
    rows.append(dict(stratum="loci_with_>=20_reads", **q(st[st.n_reads >= 20].n_paths)))
    for lo, hi in [(1, 1), (2, 4), (5, 9), (10, 10**6)]:
        sub = st[(st.n_annot >= lo) & (st.n_annot <= hi) & (st.n_reads >= 20)]
        if len(sub):
            rows.append(dict(stratum=f"annot_{lo}-{hi if hi < 10**6 else 'inf'}_reads>=20", **q(sub.n_paths)))
    df = pd.DataFrame(rows)
    print(df.to_string(index=False))
    print("fraction of loci above cap (%.0f): %.4f (%d); with >=20 reads: %.4f" % (a.cap, (st.n_paths > a.cap).mean(), (st.n_paths > a.cap).sum(), (st[st.n_reads >= 20].n_paths > a.cap).mean()))

    paths = pd.read_csv(a.paths, sep="\t", usecols=["locus", "lambda", "prior", "path"])
    sel = paths[(paths["lambda"] == a.lam) & (paths.prior == a.prior)].groupby("locus").size().rename("n_selected")
    loci = pd.read_csv(a.loci, sep="\t")
    loci["n_paths"] = pd.to_numeric(loci["n_paths"], errors="coerce").fillna(float("inf"))
    loci = loci.set_index("locus").join(sel).fillna({"n_selected": 0})
    loci = loci[~loci.skipped & (loci.n_paths >= 10)].join(st.set_index("locus")[["n_reads", "n_annot"]])
    loci = loci[loci.n_reads >= 20]
    loci["ratio"] = loci.n_paths / loci.n_selected.clip(lower=1)
    print("\noracle sparsity at lambda %.2g %s (loci with >=10 paths, >=20 reads): n=%d" % (a.lam, a.prior, len(loci)))
    print(" selected per locus: median %.0f p90 %.0f max %.0f" % tuple(loci.n_selected.quantile([0.5, 0.9, 1.0])))
    print(" |P|/|selected|: median %.1f p90 %.0f p99 %.0f; loci with ratio>=100: %.3f (%d), >=1000: %.3f (%d)" % (
        *loci.ratio.quantile([0.5, 0.9, 0.99]).tolist(), (loci.ratio >= 100).mean(), (loci.ratio >= 100).sum(), (loci.ratio >= 1000).mean(), (loci.ratio >= 1000).sum()))
    df.to_csv(a.out, sep="\t", index=False)
    loci.reset_index().to_csv(a.out.replace(".tsv", "") + ".per_locus.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
