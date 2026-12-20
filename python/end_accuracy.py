"""How accurately does each method place transcript ends?

The corroboration rates reported for real data answer a different question than they appear to. They
count how often a reported end falls inside a CAGE peak or a poly(A) cluster, which depends on how
many transcripts a method reports, on which ones it chose, and on whether it moves ends off the
annotation at all: a method that always emits the annotation's own coordinates inherits whatever
support the annotation has and never risks anything.

On simulated data the true ends are known, so end placement can be measured directly. This script
takes the transcripts that *every* method identified correctly, matched by intron chain, and reports
the distance from each method's reported end to the true end. The comparison is paired: the same
transcript, the same truth, one number per method, so neither the number of calls nor the choice of
which transcripts to report can enter. Distances are reported rather than hit rates because a hit
rate at a fixed tolerance hides whether a method is off by 5 bases or 500.

Usage: uv run python end_accuracy.py --truth truth_expressed.gtf \
         --pred isobath=a.gtf bambu=b.gtf ... --out end_accuracy.tsv
"""

import argparse
import collections

import numpy as np
import pandas as pd

from eval_real import read_gtf, intron_chain, ends


def by_chain(path):
    """intron chain -> (5' end, 3' end). Where a method reports several transcripts with the same
    chain, the widest is taken, which is the most favourable reading for that method."""
    out = {}
    for t, (chrom, strand, ex) in read_gtf(path).items():
        if len(ex) < 2:
            continue
        ch = intron_chain(chrom, strand, ex)
        span = ex[-1][1] - ex[0][0]
        if ch not in out or span > out[ch][2]:
            out[ch] = (*ends(strand, ex), span)
    return {k: (v[0], v[1]) for k, v in out.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True)
    ap.add_argument("--pred", nargs="+", required=True, help="name=path")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pd.set_option("display.width", 250)

    truth = by_chain(a.truth)
    preds = {}
    for spec in a.pred:
        name, path = spec.split("=", 1)
        preds[name] = by_chain(path)
        print(f"{name}: {len(preds[name])} multi-exon chains")

    common = sorted(set(truth) & set.intersection(*(set(v) for v in preds.values())))
    print(f"\ncommon to truth and all {len(preds)} methods: {len(common)} transcripts\n")

    d5 = {m: np.array([abs(preds[m][c][0] - truth[c][0]) for c in common], float) for m in preds}
    d3 = {m: np.array([abs(preds[m][c][1] - truth[c][1]) for c in common], float) for m in preds}
    rows = []
    for m in preds:
        rows.append(dict(
            method=m, n=len(common),
            median_5p=np.median(d5[m]), median_3p=np.median(d3[m]),
            exact_5p=(d5[m] == 0).mean(), exact_3p=(d3[m] == 0).mean(),
            within10_5p=(d5[m] <= 10).mean(), within10_3p=(d3[m] <= 10).mean(),
            within50_both=((d5[m] <= 50) & (d3[m] <= 50)).mean(),
            mean_total=float(np.mean(d5[m] + d3[m])),
        ))
    out = pd.DataFrame(rows).sort_values("within50_both", ascending=False)
    print("end placement against the true ends, same transcripts for every method:")
    print(out.round(4).to_string(index=False))

    # Paired comparison: on each transcript, whose end is closer?
    names = list(preds)
    if "isobath" in names:
        print("\npaired, per transcript: how often is isobath's end closer to the truth?")
        for m in names:
            if m == "isobath":
                continue
            for lab, d in [("5'", d5), ("3'", d3)]:
                ours, theirs = d["isobath"], d[m]
                win = float((ours < theirs).mean())
                tie = float((ours == theirs).mean())
                print(f"  vs {m:11s} {lab}: isobath closer {win:.3f}, tie {tie:.3f}, {m} closer {1 - win - tie:.3f}")
    out.to_csv(a.out, sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
