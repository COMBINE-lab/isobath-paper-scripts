"""Cross-validated predictability of annotation expression from selected features.

Every method that calls transcripts from long-read alignments sees the same thing: which reads are
compatible with which candidate structures, where those reads start and end, and how deep the locus
is. This script asks how much information that evidence carries about the quantity of interest, by
fitting supervised classifiers to selected observable and Marlin-derived features and measuring how
well they separate expressed from unexpressed annotated transcripts on held-out loci. These scores
are conditional on this feature set, candidate set, data distribution and classifier family. They
are not an information-theoretic upper bound on other methods, and a low score does not establish
non-identifiability: unmodeled read evidence or a better classifier may improve prediction.

The stratification that matters is whether a transcript has any read compatible with it and with no
other fitted candidate ("unique" evidence). The claim to be tested is that without such a read the
selected features predict expression less well. Model-derived features make this a diagnostic of
the current pipeline rather than a method-independent limit.

Usage: uv run python identifiability.py --identify solve.identify.tsv --stats loci.stats.tsv \
         --panel panel.tsv --expressed expressed_ids.txt --annotation annotation.gtf \
         [--lambda 256] [--prior g0] --out identifiability.tsv
"""

import argparse
import collections

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.dummy import DummyClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import average_precision_score, roc_auc_score


def annotation_features(path):
    """Length, exon count and tags of every annotated transcript."""
    ex = collections.defaultdict(list)
    tags = {}
    op = __import__("gzip").open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            a = line.rstrip("\n").split("\t")
            if len(a) < 9 or a[2] != "exon":
                continue
            t = a[8].split('transcript_id "')[1].split('"')[0]
            ex[t].append((int(a[3]) - 1, int(a[4])))
            if t not in tags:
                tags[t] = ("MANE_Select" in a[8], "Ensembl_canonical" in a[8], "basic" in a[8])
    rows = []
    for t, e in ex.items():
        e.sort()
        rows.append((t, sum(b - a for a, b in e), len(e), e[-1][1] - e[0][0], *tags[t]))
    return pd.DataFrame(rows, columns=["annotated_id", "tx_len", "n_exons", "genomic_span", "mane", "canonical", "basic"]).set_index("annotated_id")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--identify", required=True)
    ap.add_argument("--stats", required=True)
    ap.add_argument("--panel")
    ap.add_argument("--expressed", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--lambda", dest="lam", type=float, default=256)
    ap.add_argument("--prior", default="g0")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pd.set_option("display.width", 250)

    d = pd.read_csv(a.identify, sep="\t")
    d = d[(d["lambda"] == a.lam) & (d.prior == a.prior) & (d.annotated_id != ".")].copy()
    if a.panel:
        panel = set(pd.read_csv(a.panel, sep="\t").locus)
        d = d[d.locus.isin(panel)]
    stats = pd.read_csv(a.stats, sep="\t").set_index("locus")
    expressed = {l.strip() for l in open(a.expressed) if l.strip()}
    ann = annotation_features(a.annotation)

    d["expressed"] = d.annotated_id.isin(expressed).astype(int)
    d["locus_reads"] = d.locus.map(stats.n_reads).astype(float)
    d["locus_annot"] = d.locus.map(stats.n_annot).astype(float)
    d["locus_segments"] = d.locus.map(stats.n_segments).astype(float)
    d["locus_paths"] = pd.to_numeric(d.locus.map(stats.n_paths), errors="coerce")
    d = d.join(ann, on="annotated_id")
    d["frac_locus"] = d.n_compatible / d.locus_reads.clip(lower=1)
    d["frac_unique"] = d.n_unique / d.n_compatible.clip(lower=1)
    d["reads_per_kb"] = d.n_compatible / (d.tx_len.clip(lower=1) / 1000.0)
    d["interval_width"] = d.theta_hi - d.theta_lo
    d["log_reads"] = np.log10(1 + d.n_compatible)
    d["log_locus_reads"] = np.log10(1 + d.locus_reads)
    d["log_paths"] = np.log10(1 + d.locus_paths.fillna(0))

    feats = [
        "n_compatible", "log_reads", "frac_locus", "theta", "theta_reported", "interval_width",
        "lrt", "delta", "locus_reads", "log_locus_reads", "locus_annot", "locus_segments", "log_paths",
        "tx_len", "n_exons", "genomic_span", "mane", "canonical", "basic", "reads_per_kb",
        "novel_junctions", "novel_ends",
    ]
    feats = [f for f in feats if f in d.columns]
    groups = {
        "evidence only": ["n_compatible", "log_reads", "frac_locus", "theta", "theta_reported", "interval_width", "lrt", "delta", "locus_reads", "log_locus_reads", "locus_annot", "locus_segments", "log_paths", "novel_junctions", "novel_ends"],
        "annotation only": ["tx_len", "n_exons", "genomic_span", "mane", "canonical", "basic", "locus_annot"],
        "read counts only": ["n_compatible", "log_reads", "frac_locus", "locus_reads", "log_locus_reads"],
        "locus only": ["locus_reads", "log_locus_reads", "locus_annot", "locus_segments", "log_paths"],
    }
    strata = {
        "unique >= 1": d[d.n_unique >= 1],
        "unique == 0": d[d.n_unique == 0],
        "all": d,
    }
    rows = []
    preds = {}
    for name, sub in strata.items():
        sub = sub.dropna(subset=["expressed"])
        if len(sub) < 200 or sub.expressed.nunique() < 2:
            continue
        y = sub.expressed.values
        grp = sub.locus.values  # never train and test on the same locus
        cv = GroupKFold(n_splits=5)
        specs = [("gradient boosting", HistGradientBoostingClassifier(max_iter=300, random_state=a.seed), feats)]
        specs += [(f"boosting, {g}", HistGradientBoostingClassifier(max_iter=300, random_state=a.seed), [c for c in cs if c in d.columns]) for g, cs in groups.items()]
        specs += [("logistic", LogisticRegression(max_iter=2000), feats), ("prevalence only", DummyClassifier(strategy="prior"), feats)]
        for model_name, model, cols in specs:
            X = sub[cols].astype(float).replace([np.inf, -np.inf], np.nan).values
            pred = np.zeros(len(y))
            for tr, te in cv.split(X, y, grp):
                Xtr, Xte = X[tr], X[te]
                if model_name == "logistic":
                    mu = np.nanmean(Xtr, axis=0)
                    sd = np.nanstd(Xtr, axis=0) + 1e-9
                    Xtr = np.nan_to_num((Xtr - mu) / sd)
                    Xte = np.nan_to_num((Xte - mu) / sd)
                m = model.__class__(**model.get_params())
                m.fit(Xtr, y[tr])
                pred[te] = m.predict_proba(Xte)[:, 1]
            if model_name == "gradient boosting":
                preds[name] = pred.copy()
            rows.append(
                dict(
                    stratum=name, model=model_name, n=len(y), prevalence=float(y.mean()),
                    auc=roc_auc_score(y, pred) if len(set(y)) > 1 else np.nan,
                    average_precision=average_precision_score(y, pred),
                )
            )
        # Single-feature baselines, to show which observable carries the information.
        for f in ["n_unique", "lrt", "n_compatible", "frac_locus", "theta"]:
            if f in sub.columns and sub[f].nunique() > 1:
                v = sub[f].astype(float).fillna(0).values
                rows.append(dict(stratum=name, model=f"single: {f}", n=len(y), prevalence=float(y.mean()), auc=roc_auc_score(y, v), average_precision=average_precision_score(y, v)))
    # Within-locus discrimination: can any score rank a locus's own candidates? A locus-level
    # covariate (depth, complexity) cannot, by construction, so this isolates evidence that
    # distinguishes one transcript from its co-compatible siblings.
    def within_locus_auc(loci, labels, score):
        """Fraction of correctly ordered (expressed, unexpressed) pairs *within* the same locus.
        A score that only reflects locus-level covariates scores 0.5 here by construction."""
        conc = disc = ties = 0.0
        df = pd.DataFrame({"locus": loci, "y": labels, "s": score})
        for _, g in df.groupby("locus"):
            pos = g.s.values[g.y.values == 1]
            neg = g.s.values[g.y.values == 0]
            if len(pos) == 0 or len(neg) == 0:
                continue
            diff = pos[:, None] - neg[None, :]
            conc += float((diff > 0).sum())
            disc += float((diff < 0).sum())
            ties += float((diff == 0).sum())
        tot = conc + disc + ties
        return ((conc + 0.5 * ties) / tot if tot else np.nan), int(tot)

    wl = []
    for name, sub in strata.items():
        sub = sub.dropna(subset=["expressed"])
        if len(sub) < 200 or name not in preds:
            continue
        y = sub.expressed.values
        loci = sub.locus.values
        auc, npairs = within_locus_auc(loci, y, preds[name])
        wl.append(dict(stratum=name, score="gradient boosting (all features)", within_locus_auc=auc, n_pairs=npairs))
        for f in ["n_compatible", "frac_locus", "theta", "lrt", "n_unique", "tx_len"]:
            if f in sub.columns:
                auc, npairs = within_locus_auc(loci, y, sub[f].astype(float).fillna(0).values)
                wl.append(dict(stratum=name, score=f, within_locus_auc=auc, n_pairs=npairs))
    wldf = pd.DataFrame(wl)
    print("\nwithin-locus discrimination (0.5 = the evidence cannot order a locus's own candidates):")
    print(wldf.round(4).to_string(index=False))
    wldf.to_csv(a.out.replace(".tsv", "") + ".within_locus.tsv", sep="\t", index=False, float_format="%.4f")

    out = pd.DataFrame(rows)
    print(out.round(4).to_string(index=False))
    out.to_csv(a.out, sep="\t", index=False, float_format="%.4f")

    # What each tier of ours does on the same strata, for context.
    print("\ncomposition by unique-read count:")
    d["ubin"] = pd.cut(d.n_unique, [-1, 0, 1, 2, 4, 9, 1e9], labels=["0", "1", "2", "3-4", "5-9", ">=10"])
    print(d.groupby("ubin", observed=True).agg(n=("expressed", "size"), expressed=("expressed", "mean"), identified=("tier", lambda s: (s == "identified").mean())).round(3).to_string())


if __name__ == "__main__":
    main()
