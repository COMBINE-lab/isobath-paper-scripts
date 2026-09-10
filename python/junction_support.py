"""Read-level junction support in both libraries, independent of any method's calls.

A novel junction called on one platform and not on the other has two very different explanations. The
other platform's reads may contradict it, in which case the call is an artifact of the first platform.
Or the other platform's reads may support it perfectly well while the method simply failed to report
it, in which case the call is fine and the cross-platform statistic is measuring recall, not precision.
Method output cannot tell these apart. This script counts, for every junction, how many reads in each
raw alignment file carry it, so the distinction can be made directly.

Usage: uv run python junction_support.py --bam ../data/wtc11/aln/pacbio.bam --out ../data/wtc11/junc.pacbio.tsv
"""

import argparse
import collections

import pysam


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--min-anchor", type=int, default=10, help="bases of aligned block required on each side")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    counts = collections.Counter()
    n = 0
    with pysam.AlignmentFile(a.bam, "rb") as f:
        for r in f.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            n += 1
            if n % 2_000_000 == 0:
                print(f"{n:,} reads, {len(counts):,} junctions", flush=True)
            blocks = r.get_blocks()
            if len(blocks) < 2:
                continue
            strand = "-" if r.is_reverse else "+"
            for (s1, e1), (s2, e2) in zip(blocks, blocks[1:]):
                if e1 == s2:  # deletion-free adjacency, not an intron
                    continue
                if e1 - s1 < a.min_anchor or e2 - s2 < a.min_anchor:
                    continue
                counts[(r.reference_name, strand, e1, s2)] += 1
    print(f"{n:,} primary reads, {len(counts):,} distinct junctions", flush=True)
    with open(a.out, "w") as out:
        out.write("chrom\tstrand\tdonor\tacceptor\treads\n")
        for (c, s, d, acc), v in sorted(counts.items()):
            out.write(f"{c}\t{s}\t{d}\t{acc}\t{v}\n")


if __name__ == "__main__":
    main()
