"""Mechanical Gate -1A failure audit.

Joins, per expressed multi-exon truth transcript:
  * truth_support.tsv   (reads aligned from it, full-length reads, exact-chain reads)
  * truthcheck.tsv      (locus, whether the inference graph contains the truth path)
  * eval per_truth.tsv  (recovered or not, per method)
and assigns each method's false negatives to a class:

  U0  no aligned read from this transcript                        (not addressable)
  U1  aligned reads exist but no read carries the exact chain and
      the graph does not contain the path                          (upstream / evidence absent)
  G1  a read carries the exact chain but the graph lacks the path  (our graph construction)
  C1  graph contains the path, no full-length read                 (needs collective evidence)
  P1  graph contains the path and full-length reads exist          (path selection failure)

Usage: uv run python audit_failures.py --support S.tsv --truthcheck T.tsv --per-truth E.per_truth.tsv \
           [--regions loci.stats.tsv] --out audit.tsv
"""

import argparse

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--support", required=True)
    ap.add_argument("--truthcheck", required=True)
    ap.add_argument("--per-truth", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sup = pd.read_csv(a.support, sep="\t").set_index("transcript")
    tc = pd.read_csv(a.truthcheck, sep="\t").set_index("transcript")
    pt = pd.read_csv(a.per_truth, sep="\t")
    df = pt.join(sup[["n_aligned", "n_full_length", "n_chain_exact", "n_compatible"]], on="transcript", rsuffix="_s")
    df = df.join(tc[["locus", "in_locus", "mappable", "in_graph", "n_paths"]], on="transcript")

    def cls(r):
        if r.recovered_ic:
            return "TP"
        if r.n_aligned == 0:
            return "U0"
        if not bool(r.in_graph):
            return "G1" if r.n_chain_exact > 0 else "U1"
        if r.n_full_length == 0:
            return "C1"
        return "P1"

    df["class"] = df.apply(cls, axis=1)
    df.to_csv(a.out, sep="\t", index=False)
    summ = df.groupby(["method", "class"]).size().unstack(fill_value=0)
    summ["n_truth"] = summ.sum(axis=1)
    for c in ["U0", "U1", "G1", "C1", "P1"]:
        if c not in summ:
            summ[c] = 0
    fn = summ[["U0", "U1", "G1", "C1", "P1"]].sum(axis=1)
    summ["addressable_frac_of_FN"] = (summ["C1"] + summ["P1"]) / fn.clip(lower=1)
    summ["addressable_frac_of_FN_excl_U0"] = (summ["C1"] + summ["P1"]) / (fn - summ["U0"]).clip(lower=1)
    print(summ.to_string())
    summ.to_csv(a.out.replace(".tsv", "") + ".summary.tsv", sep="\t", float_format="%.4f")


if __name__ == "__main__":
    main()
