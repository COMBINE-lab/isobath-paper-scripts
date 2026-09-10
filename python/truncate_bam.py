"""Gate -1C construction: in-silico truncation of aligned reads from selected truth transcripts.

Modes
  --mode nofl    drop every read from a target transcript whose aligned intron chain equals the
                 transcript's chain and whose ends are within --end-tol of the transcript ends
                 (i.e. remove full-length evidence, keep partial reads as they are)
  --mode drop    drop every read from a target transcript (truth sparsification control)
  --mode trunc   for every read from a target transcript, independently truncate the 5' end with
                 probability --p5 and the 3' end with probability --p3 (transcript orientation) to a
                 uniformly chosen position inside the alignment; truncated query bases are removed
                 (not soft-clipped), so poly(A) evidence disappears with a truncated 3' end.
                 Reads whose remaining aligned span would be shorter than --min-len are dropped.

Target transcripts: --targets FILE (ids) or --target-frac F (deterministic hash of the id).
Reads not from targets are copied unchanged. Output BAM is coordinate-sorted and indexed.

Usage: uv run python truncate_bam.py --bam in.bam --out out.bam --truth-gtf truth.gtf \
         --read-to-isoform r2i.tsv.gz --mode trunc --p5 0.85 --p3 0.3 --target-frac 0.5 --seed 1
"""

import argparse
import collections
import gzip
import random
import zlib

import pysam

CONSUMES_REF = {0, 2, 3, 7, 8}
CONSUMES_QRY = {0, 1, 4, 7, 8}


def load_truth(path):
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
        introns = tuple((e[k][1], e[k + 1][0]) for k in range(len(e) - 1))
        out[t] = (meta[t][0], meta[t][1], e[0][0], e[-1][1], introns)
    return out


def read_introns(r):
    pos = r.reference_start
    out = []
    for op, l in r.cigartuples:
        if op in CONSUMES_REF:
            if op == 3:
                out.append((pos, pos + l))
            pos += l
    return tuple(out)


def clip_alignment(r, new_start, new_end):
    """Return (cigartuples, qstart, qend, ref_start) restricted to reference [new_start, new_end).
    Query positions are in the stored (reference-oriented) sequence."""
    ref = r.reference_start
    q = 0
    out = []
    qstart = None
    qend = None
    ref_start = None
    for op, l in r.cigartuples:
        cr = op in CONSUMES_REF
        cq = op in CONSUMES_QRY
        if op == 4 or op == 5:
            q += l if op == 4 else 0
            continue
        if cr and cq:
            # Match-like: split at boundaries.
            a = max(ref, new_start)
            b = min(ref + l, new_end)
            if b > a:
                if qstart is None:
                    qstart = q + (a - ref)
                    ref_start = a
                out.append((op, b - a))
                qend = q + (b - ref)
            ref += l
            q += l
        elif cr:
            # Deletion or intron: keep only if strictly inside the kept interval and adjacent to kept ops.
            if ref >= new_start and ref + l <= new_end and out:
                out.append((op, l))
            ref += l
        elif cq:
            # Insertion: keep only if inside the kept interval.
            if new_start < ref < new_end and out:
                out.append((op, l))
                qend = q + l
            q += l
    # Trim leading/trailing non-match ops.
    while out and out[0][0] in (1, 2, 3):
        out.pop(0)
    while out and out[-1][0] in (1, 2, 3):
        op, l = out.pop()
        if op == 1:
            qend -= l
    return out, qstart, qend, ref_start


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--truth-gtf", required=True)
    ap.add_argument("--read-to-isoform", required=True)
    ap.add_argument("--mode", choices=["nofl", "trunc", "drop"], required=True)
    ap.add_argument("--known-only", action="store_true", help="targets are drawn from truth transcripts with ENST ids only (annotated)")
    ap.add_argument("--targets")
    ap.add_argument("--target-frac", type=float, default=1.0)
    ap.add_argument("--p5", type=float, default=0.85)
    ap.add_argument("--p3", type=float, default=0.3)
    ap.add_argument("--min-len", type=int, default=200)
    ap.add_argument("--end-tol", type=int, default=50)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--targets-out", help="write the list of target transcript ids here")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    truth = load_truth(a.truth_gtf)
    if a.targets:
        targets = {l.strip() for l in open(a.targets) if l.strip()}
    else:
        targets = {t for t in truth if (zlib.crc32(t.encode()) % 10000) / 10000.0 < a.target_frac and (not a.known_only or t.startswith("ENST"))}
    if a.targets_out:
        with open(a.targets_out, "w") as f:
            f.write("\n".join(sorted(targets)) + "\n")
    r2i = {}
    with gzip.open(a.read_to_isoform, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            r2i[p[0]] = p[1]
    inp = pysam.AlignmentFile(a.bam)
    tmp = a.out + ".unsorted.bam"
    outp = pysam.AlignmentFile(tmp, "wb", template=inp)
    n = n_target = n_dropped = n_trunc = 0
    for r in inp:
        n += 1
        t = r2i.get(r.query_name)
        if r.is_unmapped or r.is_secondary or r.is_supplementary or t not in targets or t not in truth:
            outp.write(r)
            continue
        n_target += 1
        chrom, strand, ts, te, introns = truth[t]
        if a.mode == "drop":
            n_dropped += 1
            continue
        if a.mode == "nofl":
            if read_introns(r) == introns and abs(r.reference_start - ts) <= a.end_tol and abs(r.reference_end - te) <= a.end_tol:
                n_dropped += 1
                continue
            outp.write(r)
            continue
        # trunc mode: choose new genomic interval. 5' is left for + strand, right for - strand.
        s, e = r.reference_start, r.reference_end
        cut_left = cut_right = False
        if strand == "+":
            cut_left = rng.random() < a.p5
            cut_right = rng.random() < a.p3
        else:
            cut_right = rng.random() < a.p5
            cut_left = rng.random() < a.p3
        new_s, new_e = s, e
        if cut_left:
            new_s = rng.randint(s, e - 1)
        if cut_right:
            new_e = rng.randint(new_s + 1, e)
        if not (cut_left or cut_right):
            outp.write(r)
            continue
        cig, qs, qe, rs = clip_alignment(r, new_s, new_e)
        if not cig or qs is None or qe is None or sum(l for op, l in cig if op in CONSUMES_REF and op != 3) < a.min_len:
            n_dropped += 1
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # Keep original soft clips at ends that were not cut.
        lead = r.cigartuples[0][1] if (r.cigartuples[0][0] == 4 and not cut_left) else 0
        trail = r.cigartuples[-1][1] if (r.cigartuples[-1][0] == 4 and not cut_right) else 0
        new_cig = ([(4, lead)] if lead else []) + cig + ([(4, trail)] if trail else [])
        qseq = (seq[qs - lead : qs] if lead else "") + seq[qs:qe] + (seq[qe : qe + trail] if trail else "")
        nr = pysam.AlignedSegment(inp.header)
        nr.query_name = r.query_name
        nr.flag = r.flag
        nr.reference_id = r.reference_id
        nr.reference_start = rs
        nr.mapping_quality = r.mapping_quality
        nr.cigartuples = new_cig
        nr.query_sequence = qseq
        if qual is not None:
            q0 = qs - lead
            nr.query_qualities = qual[q0 : q0 + len(qseq)]
        for tag, val in r.get_tags():
            if tag in ("NM", "MD", "ms", "AS", "nn", "cm", "s1", "s2", "de", "rl"):
                continue
            nr.set_tag(tag, val)
        outp.write(nr)
        n_trunc += 1
    outp.close()
    pysam.sort("-@", "8", "-o", a.out, tmp)
    pysam.index(a.out)
    import os

    os.remove(tmp)
    print(f"reads {n} target_reads {n_target} dropped {n_dropped} truncated {n_trunc} targets {len(targets)}")


if __name__ == "__main__":
    main()
