"""Evaluate predictions on depth-stratified subsets of a locus panel.

Splits a panel (locus, chrom, strand, start, end) into strata by locus read count and runs
eval_gtf.py on each, so that the penalty's dependence on locus depth can be read off directly
(the λ0 = m·½·log N parametrization predicts a depth-independent optimum; λ0 ∝ N does not).

Usage: uv run python depth_strata.py --exp <dir with oracle/loci.stats.tsv and eval/panel_*.tsv> \
         --split heldout --truth truth.gtf --annotation ann.gtf --pred name=a.gtf ... --out out.tsv
"""

import argparse
import os
import subprocess
import tempfile

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BINS = [(20, 100), (100, 500), (500, 2000), (2000, 10**9)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exp", required=True)
    ap.add_argument("--split", default="heldout")
    ap.add_argument("--truth", required=True)
    ap.add_argument("--annotation")
    ap.add_argument("--pred", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pd.set_option("display.width", 250)
    stats = pd.read_csv(os.path.join(a.exp, "oracle/loci.stats.tsv"), sep="\t").set_index("locus")
    panel = pd.read_csv(os.path.join(a.exp, f"eval/panel_{a.split}.tsv"), sep="\t")
    panel["n_reads"] = panel.locus.map(stats.n_reads)
    rows = []
    with tempfile.TemporaryDirectory() as wd:
        for lo, hi in BINS:
            sub = panel[(panel.n_reads >= lo) & (panel.n_reads < hi)]
            if len(sub) < 20:
                continue
            rp = os.path.join(wd, f"panel_{lo}.tsv")
            sub.to_csv(rp, sep="\t", index=False)
            out = os.path.join(wd, f"eval_{lo}.tsv")
            cmd = ["uv", "run", "python", os.path.join(HERE, "eval_gtf.py"), "--truth", a.truth, "--regions", rp, "--pred", *a.pred, "--out", out]
            if a.annotation:
                cmd[6:6] = ["--annotation", a.annotation]
            subprocess.run(cmd, check=True, capture_output=True)
            df = pd.read_csv(out, sep="\t")
            df = df[df.metric == "intron_chain"]
            df["stratum"] = f"{lo}-{hi if hi < 10**9 else 'inf'}"
            df["n_loci"] = len(sub)
            rows.append(df)
    res = pd.concat(rows)
    cols = ["stratum", "n_loci", "method", "n_pred", "n_truth", "precision", "recall", "f1"]
    print(res[cols].round(3).to_string(index=False))
    res.to_csv(a.out, sep="\t", index=False, float_format="%.4f")
    piv = res.pivot_table(index="method", columns="stratum", values="f1")
    print("\nF1 by depth stratum:")
    print(piv.round(3).to_string())
    print("\nbest λ per stratum:", {c: piv[c].idxmax() for c in piv.columns})


if __name__ == "__main__":
    main()
