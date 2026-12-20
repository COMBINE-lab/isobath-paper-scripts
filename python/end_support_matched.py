"""End support at matched call volume.

The fraction of a method's calls whose ends agree with CAGE peaks or poly(A) clusters depends on how
many calls it makes. Every method orders its own calls by abundance, and the weakly supported ones
sit at the bottom of that order, so a method reporting 35,000 transcripts is compared against one
reporting 27,000 on unequal terms. This script ranks each method's calls by its own abundance
estimate and reports support over the top n for a common n, which is the same comparison the novel
discovery sweep makes for spike-ins.

Usage: uv run python end_support_matched.py --run-dir ../data/wtc11/run --annotation ../data/wtc11/annotation.gtf \
         --cage ../data/wtc11/orthogonal/cage_peaks.bed --polya ../data/wtc11/orthogonal/polya_sites.bed
"""

import argparse
import collections
import os

import pandas as pd

from eval_real import read_gtf, intron_chain, ends, Sites
from eval_quant_real import gtf_attr, table


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--cage", required=True)
    ap.add_argument("--polya", required=True)
    ap.add_argument("--tol", type=int, default=50)
    ap.add_argument("--dataset", default="pacbio")
    a = ap.parse_args()
    pd.set_option("display.width", 250)

    ann = read_gtf(a.annotation)
    ann_chains = {intron_chain(*v) for v in ann.values() if len(v[2]) > 1}
    cage, polya = Sites(a.cage), Sites(a.polya)
    b = os.path.join(a.run_dir, a.dataset)

    def abundances(gtf, kind):
        if kind == "isobath":
            return gtf_attr(gtf, "theta")
        if kind == "stringtie":
            return gtf_attr(gtf, "TPM")
        if kind == "bambu":
            return table(os.path.join(os.path.dirname(gtf), "counts_transcript.txt"))
        if kind == "isoquant":
            return table(os.path.join(os.path.dirname(gtf), "OUT.discovered_transcript_tpm.tsv"))
        return {}

    specs = {
        "isobath": (f"{b}/oracle/solve.lambda256.g0-rep.gtf", "isobath"),
        "bambu": (f"{b}/baselines/bambu/bambu.expressed.gtf", "bambu"),
        "stringtie3": (f"{b}/baselines/stringtie3.gtf", "stringtie"),
        "isoquant": (f"{b}/baselines/isoquant/OUT/OUT.transcript_models.gtf", "isoquant"),
    }
    per = {}
    for m, (gtf, kind) in specs.items():
        if not os.path.exists(gtf):
            continue
        est = abundances(gtf, kind)
        recs = []
        for t, (chrom, strand, ex) in read_gtf(gtf).items():
            if len(ex) < 2 or intron_chain(chrom, strand, ex) in ann_chains is False:
                pass
            if len(ex) < 2:
                continue
            if intron_chain(chrom, strand, ex) not in ann_chains:
                continue  # annotated calls only; novel calls are compared separately
            e5, e3 = ends(strand, ex)
            recs.append((float(est.get(t, 0.0)), cage.hit(chrom, strand, e5, a.tol), polya.hit(chrom, strand, e3, a.tol)))
        recs.sort(key=lambda r: -r[0])
        per[m] = recs
        print(f"{m}: {len(recs)} annotated calls, {sum(1 for r in recs if r[0] > 0)} with a positive abundance")

    n = min(len(v) for v in per.values())
    print(f"\nmatched volume: top {n} calls by each method's own abundance")
    rows = []
    for m, recs in per.items():
        for label, sub in [("all calls", recs), (f"top {n}", recs[:n])]:
            rows.append(dict(method=m, set=label, n=len(sub),
                             cage_5p=sum(r[1] for r in sub) / len(sub),
                             polya_3p=sum(r[2] for r in sub) / len(sub),
                             both=sum(1 for r in sub if r[1] and r[2]) / len(sub)))
    print(pd.DataFrame(rows).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
