"""Transcript-level evaluation of prediction GTFs against an expressed-truth GTF via gffcompare.

Metrics (multi-exon transcripts unless --include-mono):
  * intron-chain match: gffcompare class '=' (complete intron chain match, ends free)
  * full match: '=' plus both ends within --end-tol of the truth transcript ends
Precision = matched predictions / predictions; recall = matched truth / truth. Truth can be
restricted to a locus set (--loci-bed) and stratified with a support table (truth_support.py).

Usage: uv run python eval_gtf.py --truth truth_expressed.gtf --pred name1=a.gtf name2=b.gtf \
          [--support truth_support.tsv] [--counts counts.tsv.gz] [--end-tol 50] --out eval.tsv
"""

import argparse
import collections
import gzip
import os
import subprocess
import tempfile

import pandas as pd


def load_gtf(path):
    ex = collections.defaultdict(list)
    meta = {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            a = line.rstrip("\n").split("\t")
            if len(a) < 9 or a[2] != "exon":
                continue
            tid = a[8].split('transcript_id "')[1].split('"')[0]
            ex[tid].append((int(a[3]) - 1, int(a[4])))
            meta[tid] = (a[0], a[6])
    out = {}
    for t, e in ex.items():
        e.sort()
        out[t] = (meta[t][0], meta[t][1], e[0][0], e[-1][1], len(e))
    return out


def run_gffcompare(truth, pred, workdir):
    # gffcompare writes .tmap/.refmap next to the query file, so link the query into the workdir.
    q = os.path.join(workdir, "q.gtf")
    os.symlink(os.path.abspath(pred), q)
    subprocess.run(["gffcompare", "-r", os.path.abspath(truth), "-o", "gc", "q.gtf"], check=True, capture_output=True, cwd=workdir)
    tmap = pd.read_csv(os.path.join(workdir, "gc.q.gtf.tmap"), sep="\t")
    return tmap


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True)
    ap.add_argument("--pred", nargs="+", required=True, help="name=path pairs")
    ap.add_argument("--support")
    ap.add_argument("--counts")
    ap.add_argument("--end-tol", type=int, default=50)
    ap.add_argument("--include-mono", action="store_true")
    ap.add_argument("--truth-subset", help="file with truth transcript ids to evaluate against (one per line)")
    ap.add_argument("--regions", help="TSV with columns locus,chrom,strand,start,end: restrict truth to transcripts inside a region (same strand) and predictions to those overlapping one")
    ap.add_argument("--annotation", help="annotation GTF given to the methods: splits calls and truth into known (intron chain present in the annotation) and novel")
    ap.add_argument("--per-pred", action="store_true", help="also write <out>.per_pred.tsv with the locus and match status of every prediction (for bootstrapping)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    truth = load_gtf(a.truth)
    subset = None
    if a.truth_subset:
        subset = {l.strip() for l in open(a.truth_subset) if l.strip()}
    truth_ids = {t for t, v in truth.items() if (a.include_mono or v[4] > 1) and (subset is None or t in subset)}
    regions = None
    if a.regions:
        rg = pd.read_csv(a.regions, sep="\t")
        regions = collections.defaultdict(list)
        for _, r in rg.iterrows():
            regions[(r.chrom, r.strand)].append((int(r.start), int(r.end)))
        for k in regions:
            regions[k].sort()

    def in_region(chrom, strand, s, e, contained):
        if regions is None:
            return True
        for (rs, re_) in regions.get((chrom, strand), []):
            if contained and rs <= s and e <= re_:
                return True
            if not contained and s < re_ and rs < e:
                return True
        return False

    def region_of(chrom, strand, s, e):
        """Identifier of the resampling unit a transcript belongs to: its panel region when one is
        given, otherwise its chromosome and a 1 Mb bin."""
        if regions is None:
            return f"{chrom}:{strand}:{s // 1_000_000}"
        for (rs, re_) in regions.get((chrom, strand), []):
            if s < re_ and rs < e:
                return f"{chrom}:{strand}:{rs}-{re_}"
        return f"{chrom}:{strand}:none"

    truth_ids = {t for t in truth_ids if in_region(truth[t][0], truth[t][1], truth[t][2], truth[t][3], True)}
    support = pd.read_csv(a.support, sep="\t").set_index("transcript") if a.support else None
    counts = None
    if a.counts:
        c = pd.read_csv(a.counts, sep="\t")
        c.columns = [x.lower() for x in c.columns]
        idc = [x for x in c.columns if "transcript" in x or x == "id"][0]
        cc = [x for x in c.columns if x != idc][-1]
        counts = c.set_index(idc)[cc]

    known_truth = None
    if a.annotation:
        with tempfile.TemporaryDirectory() as wd:
            tm = run_gffcompare(a.annotation, a.truth, wd)
        known_truth = set(tm[tm.class_code == "="].qry_id)
    rows = []
    strata_rows = []
    pred_rows = []
    for spec in a.pred:
        name, path = spec.split("=", 1)
        pred = load_gtf(path)
        pred_ids = {t for t, v in pred.items() if (a.include_mono or v[4] > 1) and in_region(v[0], v[1], v[2], v[3], False)}
        with tempfile.TemporaryDirectory() as wd:
            tmap = run_gffcompare(a.truth, path, wd)
        known_pred = None
        if a.annotation:
            with tempfile.TemporaryDirectory() as wd:
                tm = run_gffcompare(a.annotation, path, wd)
            known_pred = set(tm[tm.class_code == "="].qry_id)
        eq = tmap[tmap.class_code == "="]
        matched_pred_ic = set()
        matched_truth_ic = set()
        matched_pred_full = set()
        matched_truth_full = set()
        for _, r in eq.iterrows():
            q, t = r.qry_id, r.ref_id
            if q not in pred_ids or t not in truth_ids:
                continue
            matched_pred_ic.add(q)
            matched_truth_ic.add(t)
            pc, pstrand, ps, pe, _ = pred[q]
            tc, tstrand, ts, te, _ = truth[t]
            if abs(ps - ts) <= a.end_tol and abs(pe - te) <= a.end_tol:
                matched_pred_full.add(q)
                matched_truth_full.add(t)
        for metric, mp, mt in [("intron_chain", matched_pred_ic, matched_truth_ic), ("full", matched_pred_full, matched_truth_full)]:
            prec = len(mp) / max(len(pred_ids), 1)
            rec = len(mt) / max(len(truth_ids), 1)
            f1 = 2 * prec * rec / max(prec + rec, 1e-12)
            row = dict(method=name, metric=metric, n_pred=len(pred_ids), n_truth=len(truth_ids), tp_pred=len(mp), tp_truth=len(mt), precision=prec, recall=rec, f1=f1)
            if known_pred is not None:
                kp = {q for q in pred_ids if q in known_pred}
                npred = pred_ids - kp
                kt = {t for t in truth_ids if t in known_truth}
                nt = truth_ids - kt
                row.update(
                    n_known_calls=len(kp), prec_known=len(kp & mp) / max(len(kp), 1),
                    n_novel_calls=len(npred), prec_novel=len(npred & mp) / max(len(npred), 1),
                    n_known_truth=len(kt), recall_known=len(kt & mt) / max(len(kt), 1),
                    n_novel_truth=len(nt), recall_novel=len(nt & mt) / max(len(nt), 1),
                )
            rows.append(row)
        if a.per_pred:
            for q in pred_ids:
                pc, ps_, pstart, pend, _ = pred[q]
                pred_rows.append(dict(method=name, pred=q, unit=region_of(pc, ps_, pstart, pend), matched_ic=q in matched_pred_ic, matched_full=q in matched_pred_full))
        if support is not None:
            for t in truth_ids:
                s = support.loc[t] if t in support.index else None
                nfl = int(s.n_full_length) if s is not None else -1
                nal = int(s.n_aligned) if s is not None else -1
                stratum = "no_reads" if nal == 0 else ("no_full_length" if nfl == 0 else "full_length")
                ab = float(counts.get(t, 0)) if counts is not None else float("nan")
                strata_rows.append(dict(method=name, transcript=t, stratum=stratum, n_aligned=nal, n_full_length=nfl, count=ab, recovered_ic=t in matched_truth_ic, recovered_full=t in matched_truth_full, unit=region_of(truth[t][0], truth[t][1], truth[t][2], truth[t][3])))
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False, float_format="%.4f")
    print(pd.DataFrame(rows).to_string(index=False))
    if pred_rows:
        pd.DataFrame(pred_rows).to_csv(a.out.replace(".tsv", "") + ".per_pred.tsv", sep="\t", index=False)
    if strata_rows:
        st = pd.DataFrame(strata_rows)
        st.to_csv(a.out.replace(".tsv", "") + ".per_truth.tsv", sep="\t", index=False)
        summ = st.groupby(["method", "stratum"]).agg(n=("transcript", "size"), recall_ic=("recovered_ic", "mean"), recall_full=("recovered_full", "mean")).reset_index()
        summ.to_csv(a.out.replace(".tsv", "") + ".strata.tsv", sep="\t", index=False, float_format="%.4f")
        print(summ.to_string(index=False))


if __name__ == "__main__":
    main()
