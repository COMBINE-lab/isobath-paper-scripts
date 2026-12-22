"""One-to-one transcript recovery and a separate distinct-intron-chain view.

Exact chromosome, strand and intron chains define multi-exon compatibility. Each prediction and
truth transcript is used at most once, so duplicate endpoint variants cannot inflate precision.
Full matches additionally require both ends within --end-tol. The assignment first maximizes
cardinality, then minimizes endpoint error. Known/novel columns refer explicitly to annotation
CHAIN membership, not to exact annotation transcript identity.

--per-pred exports both prediction and truth records with a common union-locus resampling map,
built from annotation, truth and every prediction set; historic chromosome/1Mb bins are not used.
"""

import argparse
import collections
import os
import subprocess

import pandas as pd

from transcript_matching import chain_key, known_ids, load_transcripts, match_transcripts, union_loci


def load_gtf(path):
    """Legacy metadata API used by other scripts; matching uses complete exon structures."""
    return {tid: (t.chrom, t.strand, t.start, t.end, len(t.exons)) for tid, t in load_transcripts(path).items()}


def run_gffcompare(truth, pred, workdir):
    """Legacy helper retained for external callers; not used for transcript recovery here."""
    os.symlink(os.path.abspath(pred), os.path.join(workdir, "q.gtf"))
    subprocess.run(["gffcompare", "-r", os.path.abspath(truth), "-o", "gc", "q.gtf"], check=True, capture_output=True, cwd=workdir)
    return pd.read_csv(os.path.join(workdir, "gc.q.gtf.tmap"), sep="\t")


def metric_row(name, metric, npred, ntruth, tp):
    precision, recall = tp / npred if npred else 0.0, tp / ntruth if ntruth else 0.0
    return dict(method=name, metric=metric, n_pred=npred, n_truth=ntruth, tp_pred=tp, tp_truth=tp,
                precision=precision, recall=recall, f1=2 * tp / (npred + ntruth) if npred + ntruth else 0.0)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--pred", nargs="+", required=True)
    ap.add_argument("--support")
    ap.add_argument("--counts")
    ap.add_argument("--end-tol", type=int, default=50)
    ap.add_argument("--include-mono", action="store_true", help="include monoexons with >=80%% reciprocal overlap eligibility")
    ap.add_argument("--truth-subset")
    ap.add_argument("--regions", help="TSV chrom,strand,start,end: truth contained, predictions overlapping")
    ap.add_argument("--annotation")
    ap.add_argument("--per-pred", action="store_true", help="export per_pred, per_truth and explicit union-locus map")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.end_tol < 0:
        ap.error("--end-tol must be nonnegative")
    truth_all = load_transcripts(a.truth)
    annotation = load_transcripts(a.annotation) if a.annotation else {}
    preds_all = {}
    for spec in a.pred:
        name, path = spec.split("=", 1)
        if name in preds_all or name in ("truth", "annotation"):
            ap.error(f"duplicate or reserved method name: {name}")
        preds_all[name] = load_transcripts(path)
    assignment, units = union_loci({"truth": truth_all, "annotation": annotation, **preds_all})
    subset = set(open(a.truth_subset).read().split()) if a.truth_subset else None
    regions = collections.defaultdict(list)
    if a.regions:
        for r in pd.read_csv(a.regions, sep="\t").itertuples():
            regions[(r.chrom, r.strand)].append((int(r.start), int(r.end)))
    def eligible(tx, contained):
        if not a.include_mono and len(tx.exons) < 2:
            return False
        return not a.regions or any((s <= tx.start and tx.end <= e) if contained else (tx.start < e and s < tx.end)
                                    for s, e in regions[(tx.chrom, tx.strand)])
    truth = {t: tx for t, tx in truth_all.items() if eligible(tx, True) and (subset is None or t in subset)}
    support = pd.read_csv(a.support, sep="\t").set_index("transcript") if a.support else None
    counts = None
    if a.counts:
        c = pd.read_csv(a.counts, sep="\t")
        c.columns = [x.lower() for x in c.columns]
        idc = next(x for x in c.columns if "transcript" in x or x == "id")
        counts = c.set_index(idc)[[x for x in c.columns if x != idc][-1]]
    kt = known_ids(truth, annotation) if a.annotation else set()
    rows, pred_rows, truth_rows = [], [], []
    for name, values in preds_all.items():
        pred = {t: tx for t, tx in values.items() if eligible(tx, False)}
        matches = {"ic": match_transcripts(pred, truth), "full": match_transcripts(pred, truth, a.end_tol)}
        kp = known_ids(pred, annotation) if a.annotation else set()
        for short, metric in (("ic", "intron_chain"), ("full", "full")):
            mp, mt = set(matches[short]), set(matches[short].values())
            row = metric_row(name, metric, len(pred), len(truth), len(mp))
            row.update(evaluation_unit="transcript", matching="one_to_one_max_cardinality_min_endpoint_distance",
                       end_tolerance=a.end_tol if short == "full" else "unrestricted", annotation_novelty="intron_chain")
            if a.annotation:
                npred, nt = set(pred) - kp, set(truth) - kt
                row.update(n_known_calls=len(kp), prec_known=len(kp & mp) / max(len(kp), 1),
                           n_novel_calls=len(npred), prec_novel=len(npred & mp) / max(len(npred), 1),
                           n_known_truth=len(kt), recall_known=len(kt & mt) / max(len(kt), 1),
                           n_novel_truth=len(nt), recall_novel=len(nt & mt) / max(len(nt), 1))
            rows.append(row)
        pc = {chain_key(tx) for tx in pred.values() if len(tx.exons) > 1}
        tc = {chain_key(tx) for tx in truth.values() if len(tx.exons) > 1}
        row = metric_row(name, "distinct_intron_chain", len(pc), len(tc), len(pc & tc))
        row.update(evaluation_unit="distinct_multi_exon_chain", matching="set_intersection", end_tolerance="unrestricted", annotation_novelty="intron_chain")
        rows.append(row)
        if a.per_pred:
            for q in sorted(pred):
                pred_rows.append(dict(method=name, pred=q, unit=assignment[(name, q)], resampling_unit="union_locus",
                                      matched_ic=q in matches["ic"], matched_full=q in matches["full"],
                                      truth_ic=matches["ic"].get(q, "."), truth_full=matches["full"].get(q, ".")))
        if a.per_pred or support is not None:
            recovered = {key: set(value.values()) for key, value in matches.items()}
            for tid in sorted(truth):
                s = support.loc[tid] if support is not None and tid in support.index else None
                nfl, nal = (int(s.n_full_length), int(s.n_aligned)) if s is not None else (-1, -1)
                stratum = "unknown" if nal < 0 else "no_reads" if nal == 0 else "no_full_length" if nfl == 0 else "full_length"
                truth_rows.append(dict(method=name, transcript=tid, stratum=stratum, n_aligned=nal, n_full_length=nfl,
                                       count=float(counts.get(tid, 0)) if counts is not None else float("nan"),
                                       recovered_ic=tid in recovered["ic"], recovered_full=tid in recovered["full"],
                                       unit=assignment[("truth", tid)], resampling_unit="union_locus"))
    prefix = a.out.removesuffix(".tsv")
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False, float_format="%.6f")
    print(pd.DataFrame(rows).to_string(index=False))
    if a.per_pred:
        pd.DataFrame(pred_rows, columns=["method", "pred", "unit", "resampling_unit", "matched_ic", "matched_full", "truth_ic", "truth_full"]).to_csv(prefix + ".per_pred.tsv", sep="\t", index=False)
        active = {r["unit"] for r in pred_rows + truth_rows}
        pd.DataFrame([u for u in units if u["unit"] in active]).to_csv(prefix + ".units.tsv", sep="\t", index=False)
    if a.per_pred or support is not None:
        st = pd.DataFrame(truth_rows, columns=["method", "transcript", "stratum", "n_aligned", "n_full_length", "count", "recovered_ic", "recovered_full", "unit", "resampling_unit"])
        st.to_csv(prefix + ".per_truth.tsv", sep="\t", index=False)
        st.groupby(["method", "stratum"]).agg(n=("transcript", "size"), recall_ic=("recovered_ic", "mean"), recall_full=("recovered_full", "mean")).reset_index().to_csv(prefix + ".strata.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
