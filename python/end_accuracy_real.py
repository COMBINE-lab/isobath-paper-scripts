"""End placement on real data, paired on the same transcripts.

The companion measurement on simulated data has a flaw that cannot be fixed: the simulator's truth
transcripts are annotation entries, so their true ends *are* the annotated ends, and a method that
copies the annotation is exactly right by construction. Simulation can therefore punish end
refinement but never reward it.

Real data can. The annotation's end for a transcript is not necessarily the end used in this sample,
so CAGE peaks and poly(A) clusters can disagree with the annotation and a method that moves an end
can be right to. This script makes the same paired comparison as on simulated data, on the
transcripts every method reports, but measures the distance from each reported end to the nearest
orthogonal site instead of to a truth coordinate.

Usage: uv run python end_accuracy_real.py --run-dir ../data/wtc11/run --annotation ../data/wtc11/annotation.gtf \
         --cage ../data/wtc11/orthogonal/cage_peaks.bed --polya ../data/wtc11/orthogonal/polya_sites.bed
"""

import argparse
import bisect
import collections
import os

import numpy as np
import pandas as pd

from eval_real import read_gtf, intron_chain, ends


class NearestSites:
    """Stranded intervals, queried for the distance from a point to the nearest one."""

    def __init__(self, path):
        self.by = collections.defaultdict(list)
        with open(path) as f:
            for line in f:
                a = line.rstrip("\n").split("\t")
                if len(a) >= 6:
                    self.by[(a[0], a[5])].append((int(a[1]), int(a[2])))
        self.starts = {}
        for k, v in self.by.items():
            v.sort()
            self.starts[k] = [s for s, _ in v]

    def distance(self, chrom, strand, pos):
        v = self.by.get((chrom, strand))
        if not v:
            return np.inf
        st = self.starts[(chrom, strand)]
        i = bisect.bisect_right(st, pos)
        best = np.inf
        for j in range(max(0, i - 30), min(len(v), i + 2)):
            s, e = v[j]
            d = 0 if s <= pos <= e else (s - pos if pos < s else pos - e)
            best = min(best, d)
        return float(best)


def by_chain(path):
    out = {}
    for t, (chrom, strand, ex) in read_gtf(path).items():
        if len(ex) < 2:
            continue
        ch = intron_chain(chrom, strand, ex)
        span = ex[-1][1] - ex[0][0]
        if ch not in out or span > out[ch][3]:
            out[ch] = (chrom, strand, ends(strand, ex), span)
    return {k: (v[0], v[1], v[2]) for k, v in out.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--cage", required=True)
    ap.add_argument("--polya", required=True)
    ap.add_argument("--dataset", default="pacbio")
    ap.add_argument("--out", default="../cache/bench/end_accuracy_real.tsv")
    a = ap.parse_args()
    pd.set_option("display.width", 250)

    cage, polya = NearestSites(a.cage), NearestSites(a.polya)
    b = os.path.join(a.run_dir, a.dataset)
    specs = {
        "isobath": f"{b}/oracle/solve.lambda256.g0-rep.gtf",
        "bambu": f"{b}/baselines/bambu/bambu.expressed.gtf",
        "stringtie3": f"{b}/baselines/stringtie3.gtf",
        "isoquant": f"{b}/baselines/isoquant/OUT/OUT.transcript_models.gtf",
    }
    preds = {m: by_chain(p) for m, p in specs.items() if os.path.exists(p)}
    for m, v in preds.items():
        print(f"{m}: {len(v)} multi-exon chains")
    common = sorted(set.intersection(*(set(v) for v in preds.values())))
    print(f"\ncommon to all {len(preds)} methods: {len(common)} transcripts\n")

    d5, d3 = {}, {}
    for m, v in preds.items():
        d5[m] = np.array([cage.distance(v[c][0], v[c][1], v[c][2][0]) for c in common], float)
        d3[m] = np.array([polya.distance(v[c][0], v[c][1], v[c][2][1]) for c in common], float)
    rows = []
    for m in preds:
        f5, f3 = np.isfinite(d5[m]), np.isfinite(d3[m])
        rows.append(dict(method=m, n=len(common),
                         median_5p=np.median(d5[m][f5]), median_3p=np.median(d3[m][f3]),
                         in_peak_5p=(d5[m] == 0).mean(), in_cluster_3p=(d3[m] == 0).mean(),
                         within50_5p=(d5[m] <= 50).mean(), within50_3p=(d3[m] <= 50).mean(),
                         within50_both=((d5[m] <= 50) & (d3[m] <= 50)).mean()))
    out = pd.DataFrame(rows).sort_values("within50_both", ascending=False)
    print("distance from each reported end to the nearest orthogonal site, same transcripts throughout:")
    print(out.round(4).to_string(index=False))

    print("\npaired, per transcript: how often is isobath's end nearer than the other method's?")
    for m in preds:
        if m == "isobath":
            continue
        for lab, d in [("5' (CAGE)", d5), ("3' (poly(A))", d3)]:
            ours, theirs = d["isobath"], d[m]
            ok = np.isfinite(ours) & np.isfinite(theirs)
            win = float((ours[ok] < theirs[ok]).mean())
            tie = float((ours[ok] == theirs[ok]).mean())
            print(f"  vs {m:11s} {lab:13s}: isobath nearer {win:.3f}, tie {tie:.3f}, {m} nearer {1 - win - tie:.3f}")
    out.to_csv(a.out, sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
