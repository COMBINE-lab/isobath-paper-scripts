"""Abundance accuracy of every method that quantifies, against the simulator's per-read truth.

Identification and quantification are one model here, so the abundance estimates have to be judged
on the same footing as the structures. For each method we take the transcripts whose intron chain
matches an expressed truth transcript (gffcompare class '='), convert the method's own abundance
column to TPM-like relative units, and compare with the truth's read counts.

Two views are reported:
  * matched   — only transcripts the method identified correctly. Each method is scored on its own
                success set, so this is *not* comparable across methods: a method that commits
                rarely is scored only where it was confident. Reported with n so that is visible.
  * common    — the transcripts every method identified correctly. The same set for everyone, so
                quantification accuracy is compared without identification recall entering.
  * expressed — every expressed multi-exon truth transcript, with 0 for those the method did not
                report. This is the joint identification+quantification metric.

Metrics: Spearman ρ, Pearson r on log10(1+TPM), MARD (mean |e−t|/(e+t), 0 = perfect), median
absolute log2 fold change on transcripts both call non-zero, and the fraction within two-fold.

Usage: uv run python eval_quant.py --truth truth.gtf --read-to-isoform r2i.tsv.gz \
         --quant ours=<dir>:isobath bambu=<file>:bambu ... --out quant.tsv
Each --quant entry is name=path:format; formats: isobath, bambu, isoquant, stringtie, lraa.
"""

import argparse
import collections
import gzip
import os
import subprocess
import tempfile

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from eval_gtf import load_gtf


def truth_counts(path, cache):
    """Reads per source transcript, from the simulator's read-to-isoform table."""
    if cache and os.path.exists(cache):
        return pd.read_csv(cache, sep="\t").set_index("transcript")["reads"]
    c = collections.Counter()
    with gzip.open(path, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) > 1:
                c[p[1]] += 1
    s = pd.Series(c, name="reads").rename_axis("transcript")
    if cache:
        s.reset_index().to_csv(cache, sep="\t", index=False)
    return s


def load_quant(spec):
    """Returns (gtf_path, Series indexed by the GTF's transcript_id with a raw abundance)."""
    name, rest = spec.split("=", 1)
    path, fmt = rest.rsplit(":", 1)
    if fmt == "isobath":
        # <dir> holds oracle/solve.identify.tsv and oracle/loci.stats.tsv; abundance = theta x reads.
        idf = pd.read_csv(os.path.join(path, "oracle/solve.identify.tsv"), sep="\t")
        lam = float(os.environ.get("ISOBATH_LAMBDA", "256"))
        idf = idf[(idf["lambda"] == lam) & (idf.prior == "g0") & idf.tier.isin(["identified", "representative"])]
        stats = pd.read_csv(os.path.join(path, "oracle/loci.stats.tsv"), sep="\t").set_index("locus")["n_reads"]
        eps = 0.0
        try:
            for line in open(os.path.join(path, "oracle/solve.noise.txt")):
                if line.startswith("eps\t"):
                    eps = float(line.split("\t")[1])
        except OSError:
            pass
        tid = idf.locus + "." + idf.path.str.replace("-", "_", regex=False)
        est = idf.theta_reported.values * idf.locus.map(stats).values * (1.0 - eps)
        gtf = os.path.join(path, f"oracle/solve.lambda{int(lam)}.g0-rep.gtf")
        return name, gtf, pd.Series(est, index=tid.values).groupby(level=0).sum()
    if fmt == "bambu":
        d = os.path.dirname(path)
        c = pd.read_csv(os.path.join(d, "counts_transcript.txt"), sep="\t")
        return name, path, c.set_index("TXNAME").iloc[:, 1]
    if fmt == "isoquant":
        d = os.path.dirname(path)
        c = pd.read_csv(os.path.join(d, "OUT.transcript_counts.tsv"), sep="\t", comment="#")
        c.columns = ["feature_id", "count"] + list(c.columns[2:])
        return name, path, c.set_index("feature_id")["count"]
    if fmt == "stringtie":
        est = {}
        for line in open(path):
            if line.startswith("#"):
                continue
            a = line.split("\t")
            if len(a) < 9 or a[2] != "transcript":
                continue
            t = a[8].split('transcript_id "')[1].split('"')[0]
            tpm = float(a[8].split('TPM "')[1].split('"')[0]) if 'TPM "' in a[8] else 0.0
            est[t] = tpm
        return name, path, pd.Series(est)
    if fmt == "lraa":
        d = os.path.dirname(path)
        q = None
        for f in ["lraa.LRAA.ref-guided.quant.expr", "lraa.LRAA.ref-guided.pre-cross-gene-EM.quant.expr"]:
            p = os.path.join(d, f)
            if os.path.exists(p):
                q = pd.read_csv(p, sep="\t", comment="#")
                break
        if q is None:
            raise SystemExit(f"no LRAA quant table next to {path}")
        return name, path, q.set_index("transcript_id")["TPM"]
    raise SystemExit(f"unknown quantification format {fmt}")


def match_to_truth(truth_gtf, pred_gtf):
    """pred transcript id -> truth transcript id, for intron-chain matches."""
    with tempfile.TemporaryDirectory() as wd:
        os.symlink(os.path.abspath(pred_gtf), os.path.join(wd, "q.gtf"))
        subprocess.run(["gffcompare", "-r", os.path.abspath(truth_gtf), "-o", "gc", "q.gtf"], check=True, capture_output=True, cwd=wd)
        tmap = pd.read_csv(os.path.join(wd, "gc.q.gtf.tmap"), sep="\t")
    eq = tmap[tmap.class_code == "="]
    return dict(zip(eq.qry_id, eq.ref_id))


def metrics(est, tru):
    """est, tru: aligned arrays of TPM-like values."""
    out = {}
    ok = np.isfinite(est) & np.isfinite(tru)
    est, tru = est[ok], tru[ok]
    out["n"] = len(est)
    if len(est) < 3:
        return out
    out["spearman"] = spearmanr(est, tru).correlation
    out["pearson_log"] = pearsonr(np.log10(1 + est), np.log10(1 + tru))[0]
    denom = est + tru
    out["mard"] = float(np.mean(np.abs(est - tru)[denom > 0] / denom[denom > 0]))
    both = (est > 0) & (tru > 0)
    if both.sum() > 2:
        lfc = np.abs(np.log2(est[both] / tru[both]))
        out["median_abs_log2fc"] = float(np.median(lfc))
        out["within_2fold"] = float(np.mean(lfc <= 1))
    out["n_both_nonzero"] = int(both.sum())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True)
    ap.add_argument("--read-to-isoform", required=True)
    ap.add_argument("--truth-cache")
    ap.add_argument("--quant", nargs="+", required=True)
    ap.add_argument("--include-mono", action="store_true")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pd.set_option("display.width", 250)

    truth = load_gtf(a.truth)
    truth_ids = {t for t, v in truth.items() if a.include_mono or v[4] > 1}
    tc = truth_counts(a.read_to_isoform, a.truth_cache)
    tc = tc[tc.index.isin(truth_ids)]
    total = tc.sum()
    truth_tpm = (tc / total * 1e6).to_dict()
    print(f"expressed multi-exon truth transcripts with reads: {len(tc)} ({total:.0f} reads)")

    rows = []
    per_method = {}
    for spec in a.quant:
        name, gtf, est = load_quant(spec)
        est = est[est.index.notna()]
        m = match_to_truth(a.truth, gtf)
        # Sum the method's abundance per matched truth transcript (several predictions can share a chain).
        per_truth = collections.defaultdict(float)
        for q, r in m.items():
            if r in truth_ids and q in est.index:
                v = est.loc[q]
                per_truth[r] += float(v if np.isscalar(v) else np.sum(v))
        tot = sum(per_truth.values()) or 1.0
        est_tpm = {t: v / tot * 1e6 for t, v in per_truth.items()}
        matched = sorted(set(est_tpm) & set(truth_tpm))
        r1 = metrics(np.array([est_tpm[t] for t in matched]), np.array([truth_tpm[t] for t in matched]))
        r1.update(method=name, view="matched")
        allt = sorted(truth_tpm)
        r2 = metrics(np.array([est_tpm.get(t, 0.0) for t in allt]), np.array([truth_tpm[t] for t in allt]))
        r2.update(method=name, view="expressed")
        rows += [r1, r2]
        per_method[name] = est_tpm
        print(f"{name}: matched {len(matched)} of {len(truth_tpm)} expressed")

    # Common set: every method identified these, so no method is scored on an easier subset.
    if len(per_method) > 1:
        common = sorted(set.intersection(*(set(v) for v in per_method.values())) & set(truth_tpm))
        print(f"common to all {len(per_method)} methods: {len(common)} transcripts")
        for name, est_tpm in per_method.items():
            r = metrics(np.array([est_tpm[t] for t in common]), np.array([truth_tpm[t] for t in common]))
            r.update(method=name, view="common")
            rows.append(r)
    df = pd.DataFrame(rows)
    cols = ["method", "view", "n", "n_both_nonzero", "spearman", "pearson_log", "mard", "median_abs_log2fc", "within_2fold"]
    df = df[[c for c in cols if c in df.columns]]
    print(df.round(4).to_string(index=False))
    df.to_csv(a.out, sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
