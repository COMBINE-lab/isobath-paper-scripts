"""Why does a method's reported ends agree with CAGE and poly(A) atlases more or less often?

Two mechanisms are easy to confuse. A method can place ends well, or it can decline to move them: a
tool that reports every transcript with the annotation's own start and end inherits whatever support
the annotation has, and never risks a novel end that the orthogonal data will not confirm. A method
that refines ends from the reads takes that risk on every call. Aggregate support rates reward the
second behaviour less than it deserves and the first more.

This script separates them. For each method it reports how often a reported end coincides with an
annotated end of the same transcript's locus, and then the CAGE and poly(A) support rates separately
for the calls that keep annotated ends and the calls that move them.

Usage: uv run python end_support_diag.py --run-dir ../data/wtc11/run --annotation ../data/wtc11/annotation.gtf \
         --cage ../data/wtc11/orthogonal/cage_peaks.bed --polya ../data/wtc11/orthogonal/polya_sites.bed
"""

import argparse
import bisect
import collections
import os

import pandas as pd

from eval_real import read_gtf, intron_chain, ends, Sites


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--cage", required=True)
    ap.add_argument("--polya", required=True)
    ap.add_argument("--tol", type=int, default=50)
    ap.add_argument("--end-tol", type=int, default=20, help="distance at which a reported end counts as the annotated one")
    ap.add_argument("--dataset", default="pacbio")
    a = ap.parse_args()
    pd.set_option("display.width", 250)

    ann = read_gtf(a.annotation)
    ann_chains = {intron_chain(*v) for v in ann.values() if len(v[2]) > 1}
    # Annotated 5' and 3' ends, per chromosome and strand.
    a5 = collections.defaultdict(list)
    a3 = collections.defaultdict(list)
    for chrom, strand, ex in ann.values():
        e5, e3 = ends(strand, ex)
        a5[(chrom, strand)].append(e5)
        a3[(chrom, strand)].append(e3)
    for d in (a5, a3):
        for k in d:
            d[k].sort()

    def near(d, chrom, strand, pos, tol):
        v = d.get((chrom, strand))
        if not v:
            return False
        i = bisect.bisect_left(v, pos)
        for j in (i - 1, i):
            if 0 <= j < len(v) and abs(v[j] - pos) <= tol:
                return True
        return False

    cage, polya = Sites(a.cage), Sites(a.polya)
    methods = {
        "isobath": "oracle/solve.lambda256.g0-rep.gtf",
        "bambu": "baselines/bambu/bambu.expressed.gtf",
        "stringtie3": "baselines/stringtie3.gtf",
        "isoquant": "baselines/isoquant/OUT/OUT.transcript_models.gtf",
    }
    rows = []
    for m, rel in methods.items():
        p = os.path.join(a.run_dir, a.dataset, rel)
        if not os.path.exists(p):
            continue
        recs = []
        for t, (chrom, strand, ex) in read_gtf(p).items():
            if len(ex) < 2:
                continue
            e5, e3 = ends(strand, ex)
            recs.append(dict(
                novel=intron_chain(chrom, strand, ex) not in ann_chains,
                kept5=near(a5, chrom, strand, e5, a.end_tol),
                kept3=near(a3, chrom, strand, e3, a.end_tol),
                cage=cage.hit(chrom, strand, e5, a.tol),
                polya=polya.hit(chrom, strand, e3, a.tol),
            ))
        d = pd.DataFrame(recs)
        for label, sub in [("annotated", d[~d.novel]), ("novel", d[d.novel])]:
            if not len(sub):
                continue
            kept = sub[sub.kept5]
            moved = sub[~sub.kept5]
            rows.append(dict(
                method=m, calls=label, n=len(sub),
                keeps_annotated_5p=sub.kept5.mean(), keeps_annotated_3p=sub.kept3.mean(),
                cage_all=sub.cage.mean(),
                cage_when_kept=kept.cage.mean() if len(kept) else float("nan"),
                cage_when_moved=moved.cage.mean() if len(moved) else float("nan"),
                n_moved=len(moved),
            ))
    out = pd.DataFrame(rows)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
