"""Could a per-chain order statistic place transcript ends as well as Bambu does?

Bambu groups reads by their exact intron chain and takes the 20th percentile of read starts and the
80th percentile of read ends as that structure's ends
(`bambu-processReads_utilityConstructReadClasses.R`). Isobath instead clusters read ends across the
whole locus into a shared set of admissible transcript ends, which keeps the path space finite and
gives the truncation model a fixed set of ends to reason about, but means two transcripts whose true
ends differ by less than the clustering window cannot be told apart.

This measures the ceiling of the per-chain estimator directly on our alignments, without any model:
group reads by intron chain, take the order statistic, compare with the truth. If it reproduces
Bambu's accuracy then the estimator is the difference and can be adopted at reporting time; if it does
not, the difference lies elsewhere.

Usage: uv run python chain_end_estimator.py --bam aln.bam --truth truth.gtf --annotation ann.gtf
"""

import argparse
import collections

import numpy as np
import pysam

from eval_real import read_gtf, intron_chain, ends


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--min-anchor", type=int, default=10)
    ap.add_argument("--spanned-out", help="write the chains a read spans end to end, for stratifying")
    a = ap.parse_args()

    truth = read_gtf(a.truth)
    annch = {intron_chain(c, s, ex) for c, s, ex in read_gtf(a.annotation).values() if len(ex) > 1}
    want = {}
    for t, (c, s, ex) in truth.items():
        if len(ex) < 2:
            continue
        ch = intron_chain(c, s, ex)
        if ch in annch:
            continue
        e = sorted(ex)
        # The key must carry the chromosome and strand: intron coordinates alone collide between
        # chromosomes, which silently matched reads to the wrong transcript.
        want[(c, s) + tuple(x for a2, b2 in zip(e, e[1:]) for x in (a2[1], b2[0]))] = (c, s, ends(s, ex))
    print(f"{len(want)} novel truth chains to place", flush=True)

    starts = collections.defaultdict(list)
    stops = collections.defaultdict(list)
    n = 0
    with pysam.AlignmentFile(a.bam, "rb") as f:
        for r in f.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            n += 1
            if n % 2_000_000 == 0:
                print(f"  {n:,} reads", flush=True)
            b = r.get_blocks()
            if len(b) < 2:
                continue
            key = []
            ok = True
            for (s1, e1), (s2, e2) in zip(b, b[1:]):
                if e1 == s2:
                    continue
                if e1 - s1 < a.min_anchor or e2 - s2 < a.min_anchor:
                    ok = False
                    break
                key += [e1, s2]
            if not ok or not key:
                continue
            strand = "-" if r.is_reverse else "+"
            ts = r.get_tag("ts") if r.has_tag("ts") else None
            cands = [(r.reference_name, strand)] if ts is None else [(r.reference_name, "+"), (r.reference_name, "-")]
            for cs in cands:
                k = cs + tuple(key)
                if k in want:
                    break
            else:
                continue
            if True:
                starts[k].append(b[0][0])
                stops[k].append(b[-1][1])

    hit5 = collections.Counter()
    hit3 = collections.Counter()
    tot = 0
    for k, (chrom, strand, (t5, t3)) in want.items():
        if k not in starts or len(starts[k]) < 2:
            continue
        tot += 1
        lo = sorted(starts[k])
        hi = sorted(stops[k])
        # Bambu's rule, in genomic terms: the 20% quantile of the upstream end and the 80% of the
        # downstream end, which on the reverse strand exchange roles.
        q_lo = lo[max(0, int(np.ceil(len(lo) / 5)) - 1)]
        q_hi = hi[max(0, int(np.ceil(len(hi) / 1.25)) - 1)]
        p5, p3 = (q_lo, q_hi) if strand == "+" else (q_hi, q_lo)
        for w in (0, 10, 25):
            hit5[w] += abs(p5 - t5) <= w
            hit3[w] += abs(p3 - t3) <= w
    if a.spanned_out:
        with open(a.spanned_out, "w") as fh:
            for k in want:
                if len(starts.get(k, [])) >= 2:
                    fh.write("\t".join(str(x) for x in k) + "\n")
    print(f"\nnovel chains with >=2 reads carrying that exact chain: {tot}")
    for w in (0, 10, 25):
        print(f"  per-chain order statistic within {w:>2} bp:  5' {hit5[w]/max(tot,1):.3f}   3' {hit3[w]/max(tot,1):.3f}")


if __name__ == "__main__":
    main()
