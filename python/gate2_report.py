"""Summarize a Gate -2 run: precision/recall per (regime, end_mode, method, param) and per stratum,
plus the best-F1 operating point per method. Writes summary.tsv, strata.tsv, and pr.png.

Usage: uv run python gate2_report.py RUN_DIR
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def main(run):
    run = Path(run)
    tx = pd.read_csv(run / "tx.tsv", sep="\t")
    fp = pd.read_csv(run / "fp.tsv", sep="\t")
    loc = pd.read_csv(run / "locus.tsv", sep="\t")
    keys = ["regime", "end_mode", "method", "param"]

    tx["stratum"] = "full_length"
    tx.loc[tx.full_length_reads == 0, "stratum"] = "no_full_length"
    tx.loc[tx.n_reads == 0, "stratum"] = "unexpressed"
    tx["kind"] = tx.annotated.map({True: "annotated", False: "novel"})

    tp = tx.groupby(keys).recovered.sum().rename("tp")
    nt = tx.groupby(keys).size().rename("n_truth")
    nfp = fp.groupby(keys).size().rename("fp")
    s = pd.concat([tp, nt, nfp], axis=1).fillna(0).reset_index()
    s["recall"] = s.tp / s.n_truth
    s["precision"] = s.tp / (s.tp + s.fp).clip(lower=1)
    s["f1"] = 2 * s.precision * s.recall / (s.precision + s.recall).replace(0, 1)
    s.to_csv(run / "summary.tsv", sep="\t", index=False, float_format="%.4f")

    st = tx.groupby(keys + ["stratum", "kind"]).agg(n=("recovered", "size"), recovered=("recovered", "sum")).reset_index()
    st["recall"] = st.recovered / st.n
    st.to_csv(run / "strata.tsv", sep="\t", index=False, float_format="%.4f")

    best = s.sort_values("f1", ascending=False).groupby(["regime", "end_mode", "method"]).head(1).sort_values(["regime", "end_mode", "f1"], ascending=[True, True, False])
    best.to_csv(run / "best_f1.tsv", sep="\t", index=False, float_format="%.4f")

    # No-full-length recall at the best-F1 operating point of each method.
    nofl = st[st.stratum == "no_full_length"].groupby(keys).agg(n=("n", "sum"), rec=("recovered", "sum")).reset_index()
    nofl["nofl_recall"] = nofl.rec / nofl.n.clip(lower=1)
    best2 = best.merge(nofl[keys + ["n", "nofl_recall"]], on=keys, how="left")
    best2.to_csv(run / "best_f1_with_nofl.tsv", sep="\t", index=False, float_format="%.4f")

    regimes = sorted(s.regime.unique())
    modes = sorted(s.end_mode.unique())
    fig, axes = plt.subplots(len(modes), len(regimes), figsize=(3.2 * len(regimes), 3.2 * len(modes)), squeeze=False)
    for i, em in enumerate(modes):
        for j, rg in enumerate(regimes):
            ax = axes[i][j]
            sub = s[(s.regime == rg) & (s.end_mode == em)]
            for m, g in sub.groupby("method"):
                g = g.sort_values("recall")
                ax.plot(g.recall, g.precision, marker="o", ms=3, label=m)
            ax.set_title(f"{rg} / {em}", fontsize=9)
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1.02)
            if i == len(modes) - 1:
                ax.set_xlabel("recall")
            if j == 0:
                ax.set_ylabel("precision")
    axes[0][0].legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(run / "pr.png", dpi=130)

    skipped = loc.groupby(["regime", "end_mode"]).skipped.mean()
    with open(run / "README.txt", "w") as f:
        f.write("loci: %d\n" % loc.locus.nunique())
        f.write("path count per locus (restricted): median %.0f p90 %.0f max %.0f\n" % tuple(loc[loc.end_mode == "restricted"].n_paths.quantile([0.5, 0.9, 1.0])))
        f.write("path count per locus (allends): median %.0f p90 %.0f max %.0f\n" % tuple(loc[loc.end_mode == "allends"].n_paths.quantile([0.5, 0.9, 1.0])))
        f.write("skipped fraction:\n%s\n" % skipped.to_string())
        f.write("truth-in-graph fraction: %.4f\n" % (loc.n_truth_in_graph.sum() / loc.n_truth.sum()))
    print(best2.to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
