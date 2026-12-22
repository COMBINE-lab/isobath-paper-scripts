"""Endpoint error conditional on one-to-one chain recovery by every evaluated method.

Distinct transcripts sharing an intron chain retain their multiplicity. For each method matching
maximizes chain recovery, then minimizes total endpoint error; comparison uses the intersection of
matched truth IDs. This is a conditional, truth-assisted pairing diagnostic, not discovery accuracy.
Use novel_end_tradeoff.py to score discovery and endpoint agreement jointly.
"""
import argparse
import warnings

import numpy as np
import pandas as pd

from transcript_matching import chain_key, known_ids, load_transcripts, match_transcripts


def by_chain(path):
    """Legacy widest-per-chain view, retained only for historical exploratory callers."""
    warnings.warn("by_chain collapses endpoint variants; use one-to-one transcript matching for evaluation", DeprecationWarning, stacklevel=2)
    out = {}
    for tid, tx in sorted(load_transcripts(path).items()):
        key = chain_key(tx)
        if key is not None and (key not in out or tx.end - tx.start > out[key][2]):
            out[key] = (*tx.ends, tx.end - tx.start)
    return {k: v[:2] for k, v in out.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--pred", nargs="+", required=True)
    ap.add_argument("--annotation", help="optional annotation-chain novelty strata")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    truth = {t: tx for t, tx in load_transcripts(a.truth).items() if len(tx.exons) > 1}
    annotation = load_transcripts(a.annotation) if a.annotation else {}
    known = known_ids(truth, annotation)
    preds, pairing = {}, {}
    for spec in a.pred:
        name, path = spec.split("=", 1)
        if name in preds:
            ap.error(f"duplicate method name: {name}")
        preds[name] = {t: tx for t, tx in load_transcripts(path).items() if len(tx.exons) > 1}
        pairing[name] = {tid: q for q, tid in match_transcripts(preds[name], truth).items()}
    common = set.intersection(*(set(v) for v in pairing.values())) if pairing else set()
    rows, pairs = [], []
    strata = {"all": common}
    if a.annotation:
        strata.update(known_chain=common & known, novel_chain=common - known)
    for name, pred in preds.items():
        for tid, q in sorted(pairing[name].items()):
            d5, d3 = (abs(x-y) for x,y in zip(pred[q].ends, truth[tid].ends))
            pairs.append(dict(method=name, transcript=tid, pred=q, error_5p=d5, error_3p=d3, common_to_all=tid in common))
        for stratum, tids in strata.items():
            distance = np.array([[abs(x-y) for x,y in zip(pred[pairing[name][tid]].ends, truth[tid].ends)] for tid in sorted(tids)], dtype=float).reshape(-1,2)
            d5, d3 = distance[:,0], distance[:,1]
            mean = lambda x: float(np.mean(x)) if len(x) else np.nan
            rows.append(dict(method=name, stratum=stratum, cohort="conditional_common_truth_transcript_recovery", pairing="one_to_one_min_endpoint_distance",
                             n=len(tids), n_matched_method=len(pairing[name]), n_truth=len(truth),
                             median_5p=float(np.median(d5)) if len(d5) else np.nan, median_3p=float(np.median(d3)) if len(d3) else np.nan,
                             exact_5p=mean(d5==0), exact_3p=mean(d3==0), within10_5p=mean(d5<=10), within10_3p=mean(d3<=10),
                             within50_both=mean((d5<=50)&(d3<=50)), mean_total=mean(d5+d3)))
    out = pd.DataFrame(rows)
    out.to_csv(a.out, sep="\t", index=False, float_format="%.6f")
    pd.DataFrame(pairs, columns=["method","transcript","pred","error_5p","error_3p","common_to_all"]).to_csv(a.out.removesuffix(".tsv") + ".pairs.tsv", sep="\t", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
