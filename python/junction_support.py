"""Read-level junction support in both libraries, independent of any method's calls.

A novel junction called on one platform and not on the other has two very different explanations. The
other platform may lack evidence because of coverage, alignment or calling differences. Its reads
may also support the junction while its assembly omits it. Read support is corroboration, not proof
of correctness; absence of support does not establish an artifact.
Method output cannot tell these apart. This script counts, for every junction, how many reads in each
raw alignment file carry it, so the distinction can be made directly.

Usage: uv run python junction_support.py --bam ../data/wtc11/aln/pacbio.bam --out ../data/wtc11/junc.pacbio.tsv
"""

import argparse
import collections

import pysam


def splice_junctions(cigartuples, start, min_anchor=10):
    """Only CIGAR N operations are introns; D advances reference but is not a junction.

    Anchors count M/= /X bases in each flanking exon block; insertions, deletions and clips do not
    contribute aligned anchor bases. Coordinates are genomic, zero-based and half-open.
    """
    pos, aligned = start, 0
    junctions, anchors = [], []
    for op, length in cigartuples or []:
        if op in (0, 7, 8):
            aligned += length
            pos += length
        elif op == 2:
            pos += length
        elif op == 3:
            anchors.append(aligned)
            junctions.append((pos, pos + length))
            pos += length
            aligned = 0
    anchors.append(aligned)
    return {j for i, j in enumerate(junctions) if anchors[i] >= min_anchor and anchors[i + 1] >= min_anchor}


def transcript_strand(record):
    if record.has_tag("ts") and record.get_tag("ts") in ("+", "-"):
        same = record.get_tag("ts") == "+"
        return "+" if same == (not record.is_reverse) else "-"
    if record.has_tag("XS") and record.get_tag("XS") in ("+", "-"):
        return record.get_tag("XS")
    return "."


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--min-anchor", type=int, default=10, help="bases of aligned block required on each side")
    ap.add_argument("--min-mapq", type=int, default=0)
    ap.add_argument("--strand-mode", choices=["transcript", "unstranded", "alignment"], default="transcript",
                    help="transcript uses read-relative minimap2 ts, then genomic XS; missing tags are '.'")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    counts = collections.Counter()
    n = 0
    with pysam.AlignmentFile(a.bam, "rb") as f:
        for r in f.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.mapping_quality < a.min_mapq:
                continue
            n += 1
            if n % 2_000_000 == 0:
                print(f"{n:,} reads, {len(counts):,} junctions", flush=True)
            strand = transcript_strand(r) if a.strand_mode == "transcript" else ("-" if r.is_reverse else "+") if a.strand_mode == "alignment" else "."
            for donor, acceptor in splice_junctions(r.cigartuples, r.reference_start, a.min_anchor):
                counts[(r.reference_name, strand, donor, acceptor)] += 1
    print(f"{n:,} primary reads, {len(counts):,} distinct junctions", flush=True)
    with open(a.out, "w") as out:
        out.write("chrom\tstrand\tdonor\tacceptor\treads\n")
        for (c, s, d, acc), v in sorted(counts.items()):
            out.write(f"{c}\t{s}\t{d}\t{acc}\t{v}\n")


if __name__ == "__main__":
    main()
