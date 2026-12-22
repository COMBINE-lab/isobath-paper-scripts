"""Conditional coverage diagnostics against whole-locus simulated truth fractions.

All truth transcripts assigned to a locus contribute to its denominator, including unmappable or
unreported structures. Identical graph paths are pooled. Truth is never renormalized to the called
set. Current archived intervals profile an individual coordinate conditional on the reported
support and signal/background model; comparison with a whole-locus molecule fraction is a diagnostic
of that mismatch, not unconditional or nominal 95% confidence coverage. Unmatched predictions and
nonfinite intervals are counted explicitly and excluded from conditional coverage.
"""
import argparse
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def truth_path_fractions(truthcheck, counts, missing_counts_zero=False):
    tc = truthcheck.copy()
    assigned = tc.in_locus.astype(str).str.lower().eq("true") & tc.locus.notna() & tc.locus.ne(".")
    tc = tc[assigned].copy()
    if tc.transcript.duplicated().any():
        raise ValueError("truthcheck must assign each truth transcript to at most one locus")
    tc["count"] = tc.transcript.map(counts)
    if missing_counts_zero:
        tc["count"] = tc["count"].fillna(0.0)
    if tc["count"].isna().any():
        missing = tc.loc[tc["count"].isna(), "transcript"].head().tolist()
        raise ValueError(f"counts missing assigned truth transcript IDs: {missing}")
    if (~np.isfinite(tc["count"]) | (tc["count"] < 0)).any():
        raise ValueError("truth counts must be finite and nonnegative")
    total = tc.groupby("locus")["count"].sum()
    mappable = tc.path.notna() & tc.path.ne(".")
    paths = tc[mappable].copy()
    paths["frac"] = paths["count"] / paths.locus.map(total).replace(0, np.nan)
    fractions = paths.groupby(["locus", "path"])["frac"].sum(min_count=1)
    return fractions, total


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--identify", required=True)
    ap.add_argument("--truthcheck", required=True)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--counts-column")
    ap.add_argument("--missing-counts-zero", action="store_true", help="explicitly interpret absent IDs as zero reads, for counts aggregated from all observed per-read truth IDs")
    ap.add_argument("--panel")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    tc = pd.read_csv(a.truthcheck, sep="\t", dtype={"path":str})
    counts = pd.read_csv(a.counts, sep="\t")
    counts.columns = [x.lower() for x in counts.columns]
    idc = next(x for x in counts.columns if "transcript" in x or x == "id")
    cc = a.counts_column or [x for x in counts.columns if x != idc][-1]
    if counts[idc].duplicated().any():
        ap.error("counts transcript IDs must be unique")
    truth, totals = truth_path_fractions(tc, counts.set_index(idc)[cc], a.missing_counts_zero)
    n_missing = int((tc.in_locus.astype(str).str.lower().eq("true") & ~tc.transcript.isin(counts[idc])).sum())
    idf = pd.read_csv(a.identify, sep="\t", dtype={"path":str})
    if a.panel:
        idf = idf[idf.locus.isin(set(pd.read_csv(a.panel,sep="\t").locus))]
    idf = idf[idf.tier.isin(["identified","representative"])].copy()
    rows, details = [], []
    for (lam,prior), group in idf.groupby(["lambda","prior"]):
        for tier in ("all_reported","identified","representative"):
            d = group.copy() if tier=="all_reported" else group[group.tier.eq(tier)].copy()
            if d.empty:
                continue
            d["truth_frac_whole_locus"] = [truth.get((r.locus,r.path),np.nan) for r in d.itertuples()]
            d["truth_locus_total"] = d.locus.map(totals)
            matched = d.truth_frac_whole_locus.notna()
            finite = np.isfinite(d.theta_lo)&np.isfinite(d.theta_hi)&(d.theta_lo<=d.theta_hi)
            usable=d[matched&finite]
            f=usable.truth_frac_whole_locus
            inside=(usable.theta_lo-1e-9<=f)&(f<=usable.theta_hi+1e-9)
            rho=spearmanr(usable.theta_reported,f).statistic if len(usable)>2 and usable.theta_reported.nunique()>1 and f.nunique()>1 else np.nan
            rows.append(dict(**{"lambda":lam,"prior":prior},tier=tier,n_reported=len(d),n_matched=int(matched.sum()),n_unmatched=int((~matched).sum()),n_usable=len(usable),
                             n_nonfinite_or_invalid_interval=int((~finite).sum()),coverage_conditional_whole_locus=inside.mean(),
                             median_width=(usable.theta_hi-usable.theta_lo).median(),spearman_whole_locus=rho,
                             median_abs_err_whole_locus=(usable.theta_reported-f).abs().median(),
                             target="whole_locus_truth_path_fraction",conditioning="reported_structurally_matched_with_finite_interval",
                             interval_parameter="individual_coordinate_conditional_on_reported_support_and_signal_model",
                             counts_column=cc,missing_counts_policy="absent_means_zero" if a.missing_counts_zero else "error",
                             n_assigned_truth_ids_missing_counts=n_missing))
            if tier=="all_reported":
                d["structurally_matched"]=matched
                d["valid_interval"]=finite
                details.append(d)
    out=pd.DataFrame(rows)
    out.to_csv(a.out,sep="\t",index=False,float_format="%.6f")
    if details:
        pd.concat(details).to_csv(a.out.removesuffix(".tsv")+".per_call.tsv",sep="\t",index=False)
    print(out.to_string(index=False))


if __name__=="__main__":
    main()
