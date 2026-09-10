"""Abundance agreement between platforms on real data.

Without truth, quantification accuracy cannot be measured directly. It can be bounded: the two WTC11
libraries are separate preparations of one biological sample, so a method's estimates on one should
agree with its estimates on the other. The disagreement is the method's own noise plus real platform
effects, and the platform effects are common to every method, so the ranking is interpretable even
though the absolute level is not.

Transcripts are keyed by intron chain rather than by transcript identifier, because StringTie assigns
its own identifiers that do not correspond between runs. Agreement is measured on multi-exon
structures a method reports on both platforms.

Usage: uv run python eval_quant_real.py --run-dir ../data/wtc11/run --out ../reports/wtc11_quant.tsv
"""

import argparse
import collections
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def structures(path):
    """intron chain -> transcript id, for multi-exon transcripts."""
    exons = collections.defaultdict(list)
    meta = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            a = line.rstrip("\n").split("\t")
            if len(a) < 9 or a[2] != "exon" or 'transcript_id "' not in a[8]:
                continue
            t = a[8].split('transcript_id "')[1].split('"')[0]
            exons[t].append((int(a[3]) - 1, int(a[4])))
            meta[t] = (a[0], a[6])
    out = {}
    for t, e in exons.items():
        if len(e) < 2:
            continue
        e.sort()
        chain = (meta[t][0], meta[t][1]) + tuple(x for p, q in zip(e, e[1:]) for x in (p[1], q[0]))
        out[t] = chain
    return out


def gtf_attr(path, key):
    out = {}
    with open(path) as f:
        for line in f:
            if "\ttranscript\t" not in line:
                continue
            at = line.split("\t")[8]
            if key + ' "' not in at or 'transcript_id "' not in at:
                continue
            t = at.split('transcript_id "')[1].split('"')[0]
            try:
                out[t] = float(at.split(key + ' "')[1].split('"')[0])
            except ValueError:
                pass
    return out


def table(path):
    d = pd.read_csv(path, sep="\t")
    return dict(zip(d[d.columns[0]].astype(str), d[d.columns[-1]].astype(float)))


def by_chain(gtf, values):
    """Sum abundance over transcripts sharing an intron chain."""
    chains = structures(gtf)
    out = collections.defaultdict(float)
    for t, ch in chains.items():
        if t in values:
            out[ch] += values[t]
    return dict(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pd.set_option("display.width", 250)

    est = {}
    for ds in ["pacbio", "ont"]:
        b = os.path.join(a.run_dir, ds)
        g = f"{b}/oracle/solve.lambda256.g0-rep.gtf"
        if os.path.exists(g):
            est[("ours", ds)] = by_chain(g, gtf_attr(g, "theta"))
        g, v = f"{b}/baselines/bambu/bambu.expressed.gtf", f"{b}/baselines/bambu/counts_transcript.txt"
        if os.path.exists(g) and os.path.exists(v):
            est[("bambu", ds)] = by_chain(g, table(v))
        g = f"{b}/baselines/stringtie3.gtf"
        if os.path.exists(g):
            est[("stringtie3", ds)] = by_chain(g, gtf_attr(g, "TPM"))
        g, v = f"{b}/baselines/isoquant/OUT/OUT.transcript_models.gtf", f"{b}/baselines/isoquant/OUT/OUT.discovered_transcript_tpm.tsv"
        if os.path.exists(g) and os.path.exists(v):
            est[("isoquant", ds)] = by_chain(g, table(v))

    rows = []
    for m in sorted({k[0] for k in est}):
        p, o = est.get((m, "pacbio")), est.get((m, "ont"))
        if not p or not o:
            continue
        shared = sorted(set(p) & set(o))
        if len(shared) < 100:
            continue
        x = np.array([p[t] for t in shared], float)
        y = np.array([o[t] for t in shared], float)
        x = x / x.sum() * 1e6
        y = y / y.sum() * 1e6
        both = (x > 0) & (y > 0)
        lx, ly = np.log2(x[both] + 1), np.log2(y[both] + 1)
        rows.append(dict(
            method=m, shared_structures=len(shared), both_nonzero=int(both.sum()),
            spearman=spearmanr(x, y).statistic,
            pearson_log=float(np.corrcoef(lx, ly)[0, 1]),
            median_fold_diff=float(2 ** np.median(np.abs(lx - ly))),
            within_2x=float((np.abs(lx - ly) <= 1).mean()),
        ))
    out = pd.DataFrame(rows).sort_values("spearman", ascending=False)
    print("agreement between the two platforms, on structures each method reports on both:")
    print(out.round(4).to_string(index=False))
    out.to_csv(a.out, sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
