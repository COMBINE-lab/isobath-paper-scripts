"""Calibrate the read-share identification threshold on the read-depletion control.

Transcripts with no read of their own cannot be identified by asking what they add to the fit: their
siblings already explain everything they explain. They can still be ranked, because the share of a
locus's read mass consistent with a transcript orders expressed above unexpressed siblings well
above chance. This script turns that statistic into a threshold without using the truth of the
dataset being analysed, by measuring how often a transcript that *cannot* be expressed passes it.

The null is the read-depletion control: every read of a random half of the expressed annotated
transcripts is removed and the pipeline is re-run, so any depleted transcript that is reported is
false by construction. The null is conservative — removing reads shrinks the locus totals, which
inflates the share of the remaining candidates — so a threshold chosen here admits fewer transcripts
than the same nominal rate would on undepleted data.

Usage: uv run python calibrate_share.py --control <sparsify dir with layer_<tag>> --tag FIN \
         --alpha 0.2 [--lambda 256] --out share_calibration.tsv
"""

import argparse

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--control", required=True, help="experiments/controls/sparsify/<dataset>")
    ap.add_argument("--tag", default="FIN")
    ap.add_argument("--lambda", dest="lam", type=float, default=256)
    ap.add_argument("--prior", default="g0")
    ap.add_argument("--alpha", type=float, default=0.2, help="target pass rate among transcripts that cannot be expressed")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pd.set_option("display.width", 250)

    run = f"{a.control}/layer_{a.tag}"
    d = pd.read_csv(f"{run}/oracle/solve.identify.tsv", sep="\t")
    d = d[(d["lambda"] == a.lam) & (d.prior == a.prior) & (d.annotated_id != ".")].copy()
    stats = pd.read_csv(f"{run}/oracle/loci.stats.tsv", sep="\t").set_index("locus").n_reads
    targets = {l.strip() for l in open(f"{a.control}/targets.txt") if l.strip()}
    remaining = {l.strip() for l in open(f"{a.control}/truth_remaining.txt") if l.strip()}
    d["share"] = d.n_compatible / d.locus.map(stats).clip(lower=1)
    d["null"] = d.annotated_id.isin(targets)
    d["expressed"] = d.annotated_id.isin(remaining)
    z = d[(d.n_unique == 0) & (d["null"] | d.expressed)]
    n_null, n_true = int(z["null"].sum()), int(z.expressed.sum())
    print(f"control: {len(z)} candidates with no distinguishing read ({n_null} cannot be expressed, {n_true} expressed)")

    grid = np.round(np.arange(0.0, 0.99, 0.02), 3)
    rows = []
    for tau in grid:
        p = z[z.share >= tau]
        rows.append(dict(tau=float(tau), null_rate=p["null"].sum() / max(n_null, 1), recall=p.expressed.sum() / max(n_true, 1), n_passing=len(p)))
    tab = pd.DataFrame(rows)
    ok = tab[tab.null_rate <= a.alpha]
    tau = float(ok.tau.min()) if len(ok) else float("nan")
    sel = tab[tab.tau == tau]
    print(tab[tab.tau.isin(np.round(np.arange(0, 1.0, 0.1), 3))].round(4).to_string(index=False))
    if np.isfinite(tau):
        print(f"\nsmallest threshold with null pass rate <= {a.alpha}: share >= {tau:.2f} "
              f"(null {float(sel.null_rate.iloc[0]):.3f}, recovers {float(sel.recall.iloc[0]):.3f} of the expressed ones)")
    else:
        print(f"\nno threshold reaches a null pass rate of {a.alpha}")
    tab.to_csv(a.out, sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
