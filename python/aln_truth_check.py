"""Alignment accuracy against per-read truth (LRGASP simulation): junction-exact rate,
fraction of reads whose intron chain equals the source transcript's chain, and end offsets.

Usage: uv run python aln_truth_check.py --bam X.bam --truth-gtf truth.gtf --read-to-isoform r2i.tsv.gz \
          [--max-reads 200000] [--region chr1]
"""

import argparse
import collections
import gzip

import numpy as np
import pysam


def load_gtf(path):
    ex = collections.defaultdict(list)
    meta = {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            a = line.rstrip("\n").split("\t")
            if a[2] != "exon":
                continue
            tid = a[8].split('transcript_id "')[1].split('"')[0]
            ex[tid].append((int(a[3]) - 1, int(a[4])))
            meta[tid] = (a[0], a[6])
    out = {}
    for t, e in ex.items():
        e.sort()
        out[t] = (meta[t][0], meta[t][1], e[0][0], e[-1][1], tuple((e[k][1], e[k + 1][0]) for k in range(len(e) - 1)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--truth-gtf", required=True)
    ap.add_argument("--read-to-isoform", required=True)
    ap.add_argument("--max-reads", type=int, default=200000)
    ap.add_argument("--region")
    a = ap.parse_args()
    tx = load_gtf(a.truth_gtf)
    r2i = {}
    with gzip.open(a.read_to_isoform, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            r2i[p[0]] = p[1]
    bam = pysam.AlignmentFile(a.bam)
    it = bam.fetch(a.region) if a.region else bam
    n = nj = njok = chain_ok = sub_ok = 0
    strand_ok = strand_n = 0
    d5, d3 = [], []
    for r in it:
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        t = r2i.get(r.query_name)
        if t is None or t not in tx:
            continue
        n += 1
        if n > a.max_reads:
            break
        chrom, strand, ts, te, introns = tx[t]
        pos = r.reference_start
        ri = []
        for op, l in r.cigartuples:
            if op in (0, 2, 7, 8):
                pos += l
            elif op == 3:
                ri.append((pos, pos + l))
                pos += l
        ri = tuple(ri)
        if r.reference_name == chrom:
            nj += len(ri)
            tset = set(introns)
            njok += sum(1 for x in ri if x in tset)
            if ri == introns:
                chain_ok += 1
            m = len(ri)
            if m == 0 or any(introns[i : i + m] == ri for i in range(len(introns) - m + 1)):
                sub_ok += 1
            if strand == "+":
                d5.append(r.reference_start - ts)
                d3.append(r.reference_end - te)
            else:
                d5.append(te - r.reference_end)
                d3.append(ts - r.reference_start)
        if r.has_tag("ts"):
            strand_n += 1
            inferred = ("+" if not r.is_reverse else "-") if r.get_tag("ts") == "+" else ("-" if not r.is_reverse else "+")
            strand_ok += inferred == strand
    d5 = np.array(d5)
    d3 = np.array(d3)
    print(f"reads {n} junctions {nj} junction-exact {njok/max(nj,1):.4f} full-chain-exact {chain_ok/max(n,1):.4f} chain-is-subchain {sub_ok/max(n,1):.4f}")
    print(f"ts-tag strand (read-relative interpretation) correct {strand_ok/max(strand_n,1):.4f} of {strand_n}")
    for name, d in [("5' offset (bp, + = downstream of TSS)", d5), ("3' offset (bp, + = beyond TES)", d3)]:
        q = np.quantile(d, [0.05, 0.25, 0.5, 0.75, 0.95])
        print(f"{name}: p5 {q[0]:.0f} p25 {q[1]:.0f} median {q[2]:.0f} p75 {q[3]:.0f} p95 {q[4]:.0f}; within 50bp {np.mean(np.abs(d) <= 50):.3f}")


if __name__ == "__main__":
    main()
