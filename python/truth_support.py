"""Per-truth-transcript read support from a BAM plus LRGASP per-read truth.

For every truth transcript: number of aligned reads simulated from it, number of those whose
aligned intron chain equals the transcript's chain with both ends within `--end-tol` of the
transcript ends (full-length), number whose chain is a contiguous sub-chain (compatible), and the
maximum fraction of the transcript's introns covered by one read.

Usage: uv run python truth_support.py --bam X.bam --truth-gtf truth.gtf.gz \
           --read-to-isoform PacBio.simulated.read_to_isoform.tsv.gz --out truth_support.tsv
"""

import argparse
import collections
import gzip

import pysam


def load_gtf(path):
    ex = collections.defaultdict(list)
    meta = {}
    with gzip.open(path, "rt") if path.endswith(".gz") else open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            a = line.rstrip("\n").split("\t")
            if a[2] != "exon":
                continue
            tid = a[8].split('transcript_id "')[1].split('"')[0]
            ex[tid].append((int(a[3]) - 1, int(a[4])))
            meta[tid] = (a[0], a[6])
    tx = {}
    for t, e in ex.items():
        e.sort()
        introns = tuple((e[k][1], e[k + 1][0]) for k in range(len(e) - 1))
        tx[t] = (meta[t][0], meta[t][1], e[0][0], e[-1][1], introns)
    return tx


def read_blocks(r):
    pos = r.reference_start
    blocks = []
    cur = pos
    for op, l in r.cigartuples:
        if op in (0, 2, 7, 8):
            pos += l
        elif op == 3:
            blocks.append((cur, pos))
            pos += l
            cur = pos
    blocks.append((cur, pos))
    return blocks


def is_subchain(sub, full):
    if not sub:
        return True
    n = len(sub)
    for i in range(len(full) - n + 1):
        if full[i : i + n] == sub:
            return True
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--truth-gtf", required=True)
    ap.add_argument("--read-to-isoform", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--end-tol", type=int, default=50)
    a = ap.parse_args()

    tx = load_gtf(a.truth_gtf)
    r2i = {}
    with gzip.open(a.read_to_isoform, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            r2i[p[0]] = p[1]
    stats = collections.defaultdict(lambda: [0, 0, 0, 0.0, 0])  # n_aligned, n_full, n_compatible, max_cov, n_chain_exact
    bam = pysam.AlignmentFile(a.bam)
    for r in bam:
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        t = r2i.get(r.query_name)
        if t is None or t not in tx:
            continue
        chrom, strand, ts, te, introns = tx[t]
        s = stats[t]
        s[0] += 1
        blocks = read_blocks(r)
        rin = tuple((blocks[k][1], blocks[k + 1][0]) for k in range(len(blocks) - 1))
        if r.reference_name != chrom:
            continue
        compat = is_subchain(rin, introns) and (len(introns) == 0 or True)
        if compat:
            s[2] += 1
            cov = (len(rin) / len(introns)) if introns else 1.0
            s[3] = max(s[3], cov)
            if rin == introns:
                s[4] += 1
                if abs(blocks[0][0] - ts) <= a.end_tol and abs(blocks[-1][1] - te) <= a.end_tol:
                    s[1] += 1
    with open(a.out, "w") as f:
        f.write("transcript\tchrom\tstrand\tn_introns\tn_aligned\tn_full_length\tn_chain_exact\tn_compatible\tmax_intron_cov\n")
        for t, (chrom, strand, ts, te, introns) in tx.items():
            s = stats.get(t, [0, 0, 0, 0.0, 0])
            f.write(f"{t}\t{chrom}\t{strand}\t{len(introns)}\t{s[0]}\t{s[1]}\t{s[4]}\t{s[2]}\t{s[3]:.3f}\n")


if __name__ == "__main__":
    main()
