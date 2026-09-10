"""Assemble the identification-layer ablation ladder from several layer_<tag>/eval directories.

Usage: uv run python layer_ladder.py --exp experiments/gate_minus1B/ont --rows \
         "v14 λ8 g0=eval_v14:oracle-lambda8.g0" "L1 search=layer_L1/eval:oracle-lambda8.g0" \
         "L1 id=layer_L1/eval:oracle-lambda8.g0-id" ... [--split heldout] [--out ladder.tsv]
Each row is label=<eval dir relative to --exp>:<method name in summary.tsv>.
"""

import argparse
import os

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exp", required=True)
    ap.add_argument("--rows", nargs="+", required=True)
    ap.add_argument("--split", default="heldout")
    ap.add_argument("--metric", default="intron_chain")
    ap.add_argument("--out")
    a = ap.parse_args()
    pd.set_option("display.width", 250)
    out = []
    for r in a.rows:
        label, spec = r.split("=", 1)
        d, method = spec.rsplit(":", 1)
        s = pd.read_csv(os.path.join(a.exp, d, "summary.tsv"), sep="\t")
        s = s[(s.split == a.split) & (s.metric == a.metric) & (s.method == method)]
        if s.empty:
            print("missing", r)
            continue
        row = s.iloc[0].to_dict()
        st = pd.read_csv(os.path.join(a.exp, d, "strata.tsv"), sep="\t")
        st = st[(st.split == a.split) & (st.method == method)].set_index("stratum")
        row["recall_noFL"] = st.recall_ic.get("no_full_length", float("nan"))
        row["recall_FL"] = st.recall_ic.get("full_length", float("nan"))
        row["label"] = label
        out.append(row)
    df = pd.DataFrame(out)
    cols = [c for c in ["label", "n_pred", "precision", "recall", "f1", "prec_known", "recall_known", "recall_noFL", "recall_FL", "n_novel_calls", "prec_novel", "recall_novel"] if c in df.columns]
    print(df[cols].round(3).to_string(index=False))
    if a.out:
        df[cols].to_csv(a.out, sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
