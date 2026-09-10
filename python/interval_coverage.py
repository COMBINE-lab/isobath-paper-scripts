"""Coverage of the profile-likelihood abundance intervals against per-read truth.

For every reported transcript (tier identified / representative) whose segment path equals a truth
transcript's path in the locus (truthcheck.tsv `path`), the truth abundance is the transcript's
simulated read count divided by the locus's total simulated reads (all truth transcripts assigned to
that locus). Reports coverage of [theta_lo, theta_hi], median width, and rank correlation of theta
with the truth fraction, per (lambda, prior).

Usage: uv run python interval_coverage.py --identify solve.identify.tsv --truthcheck truthcheck.tsv \
         --counts counts.tsv.gz [--panel panel_heldout.tsv] --out coverage.tsv
"""

import argparse

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--identify", required=True)
    ap.add_argument("--truthcheck", required=True)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--panel")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pd.set_option("display.width", 250)
    tc = pd.read_csv(a.truthcheck, sep="\t")
    tc = tc[tc.in_locus & tc.path.notna()]
    c = pd.read_csv(a.counts, sep="\t")
    c.columns = [x.lower() for x in c.columns]
    idc = [x for x in c.columns if "transcript" in x or x == "id"][0]
    cc = [x for x in c.columns if x != idc][-1]
    counts = c.set_index(idc)[cc]
    tc["count"] = tc.transcript.map(counts).fillna(0.0)
    tot = tc.groupby("locus")["count"].sum()
    tc["frac"] = tc["count"] / tc.locus.map(tot).replace(0, np.nan)
    # Truth transcripts with identical paths in a locus are pooled (indistinguishable structures).
    truth = tc.groupby(["locus", "path"])["frac"].sum()
    idf = pd.read_csv(a.identify, sep="\t")
    if a.panel:
        panel = set(pd.read_csv(a.panel, sep="\t").locus)
        idf = idf[idf.locus.isin(panel)]
    idf = idf[idf.tier.isin(["identified", "representative"]) & idf.theta_lo.notna()]
    rows = []
    for (lam, prior), d in idf.groupby(["lambda", "prior"]):
        key = list(zip(d.locus, d.path))
        f = np.array([truth.get(k, np.nan) for k in key])
        ok = ~np.isnan(f)
        d = d[ok].copy()
        d["truth_frac"] = f[ok]
        # Truth fraction renormalised to the reported set of the locus (comparable denominator).
        d["truth_frac_rep"] = d.truth_frac / d.groupby("locus").truth_frac.transform("sum")
        inside = ((d.theta_lo - 1e-9 <= d.truth_frac_rep) & (d.truth_frac_rep <= d.theta_hi + 1e-9)).mean()
        inside_raw = ((d.theta_lo - 1e-9 <= d.truth_frac) & (d.truth_frac <= d.theta_hi + 1e-9)).mean()
        rho = spearmanr(d.theta_reported, d.truth_frac_rep).correlation if len(d) > 2 else np.nan
        rows.append(dict(**{"lambda": lam, "prior": prior}, n_matched=len(d), coverage_renorm=inside, coverage_raw=inside_raw, median_width=(d.theta_hi - d.theta_lo).median(), spearman=rho, median_abs_err=(d.theta_reported - d.truth_frac_rep).abs().median()))
    df = pd.DataFrame(rows)
    print(df.round(3).to_string(index=False))
    df.to_csv(a.out, sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
