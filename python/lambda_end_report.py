"""What a penalty on novel transcript ends buys, and what it costs.

A penalty on novel ends is a bonus for annotated ones. Against the simulator it can only help, since
the simulator's transcripts come from the annotation and their true ends are the annotated ends. This
script reports that side and the real-data side together, so the trade-off is visible in one place.

Usage: uv run python lambda_end_report.py --sweep ../cache/lambda_end
"""

import argparse
import glob
import os
import re

import numpy as np
import pandas as pd

from eval_real import read_gtf, intron_chain, ends
from end_accuracy import by_chain
from end_accuracy_real import NearestSites, by_chain as by_chain_real


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sweep", required=True)
    ap.add_argument("--truth", default="../data/lrgasp/human_simulation/ground_truth/truth_expressed.gtf")
    ap.add_argument("--cage", default="../data/wtc11/orthogonal/cage_peaks.bed")
    ap.add_argument("--polya", default="../data/wtc11/orthogonal/polya_sites.bed")
    a = ap.parse_args()
    pd.set_option("display.width", 250)

    truth = by_chain(a.truth)
    cage, polya = NearestSites(a.cage), NearestSites(a.polya)
    vals = sorted({float(re.search(r"le([\d.]+)$", d).group(1))
                   for d in glob.glob(os.path.join(a.sweep, "sim", "le*"))})
    rows = []
    for le in vals:
        r = dict(lambda_end=le)
        p = os.path.join(a.sweep, "sim", f"le{le:g}", "solve.lambda256.g0-rep.gtf")
        if os.path.exists(p):
            pred = by_chain(p)
            common = sorted(set(truth) & set(pred))
            d5 = np.array([abs(pred[c][0] - truth[c][0]) for c in common], float)
            d3 = np.array([abs(pred[c][1] - truth[c][1]) for c in common], float)
            r.update(sim_n=len(common), sim_exact_5p=(d5 == 0).mean(), sim_exact_3p=(d3 == 0).mean(),
                     sim_within50_both=((d5 <= 50) & (d3 <= 50)).mean())
        p = os.path.join(a.sweep, "real", f"le{le:g}", "solve.lambda256.g0-rep.gtf")
        if os.path.exists(p):
            pr = by_chain_real(p)
            keys = sorted(pr)
            e5 = np.array([cage.distance(pr[c][0], pr[c][1], pr[c][2][0]) for c in keys], float)
            e3 = np.array([polya.distance(pr[c][0], pr[c][1], pr[c][2][1]) for c in keys], float)
            r.update(real_n=len(keys), real_in_peak_5p=(e5 == 0).mean(), real_in_cluster_3p=(e3 == 0).mean(),
                     real_within50_both=((e5 <= 50) & (e3 <= 50)).mean())
        rows.append(r)
    out = pd.DataFrame(rows)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
