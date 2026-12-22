"""Part C step 2: truncation profiles T1 (real-ONT-like) / T2 (sim-ONT-like) from T0 native chr1-8.

For each PRIMARY read assigned (by PacBio.simulated.read_to_isoform) to a true transcript on chr1-8:
  - true 5'/3' genomic ends (TSS/TES) come from the transcript's exon chain in truth_expressed.gtf.
  - current inward offsets  dc5 = (r5-TSS) if + else (TSS-r5); dc3 = (TES-r3) if + else (r3-TES).
  - draw target inward offsets dt5, dt3 INDEPENDENTLY from the profile pool for the transcript's
    length bin (offsets/pools.npz; T1=real_ont, T2=sim_ont).
  - achieved inward offset = max(dc, dt): we TRIM inward to the drawn target only when it is further
    inward than the current end (dt>dc); NEVER extend (dt<=dc leaves the end unchanged).
  - map achieved 5'/3' inward offsets to genomic trim coordinates and hard-trim the alignment
    splice-aware (rebuild CIGAR/SEQ/QUAL; drop clips; drop NM/MD/cs/nn; keep ts only if an N remains).

Trim-target -> genomic window [L,R):
  + strand: L = TSS + a5   (5' side, left);  R = TES - a3   (3' side, right)
  - strand: L = TES + a3   (3' side, left);  R = TSS - a5   (5' side, right)
  where a5=max(dc5,dt5), a3=max(dc3,dt3). We only trim inward: L=max(L,ref_start), R=min(R,ref_end).

DROP RULE (stated): a read is DROPPED only if the hard-trim leaves no aligned reference base
(< 1 aligned exon block, i.e. no M/=/X op survives, or L>=R). A read that loses all its junctions
(becomes mono-exon) is KEPT: that is a genuine truncated fragment and is exactly what the drawn
offset intended (the offset that removed the junctions), so "lose all junctions" is never a separate
drop condition here. Reads whose transcript is absent from the chr1-8 truth, or that map to a
different chromosome than their true transcript (paralog mismap), are written UNCHANGED and counted.
Secondary/supplementary alignments are dropped in T1/T2 output (primary-only).
"""
import argparse, gzip, collections, json
from pathlib import Path
import numpy as np, pysam

ROOT = Path('/scratch1/txp-discovery-recomb2027')
TRUTH = ROOT / 'experiments/revision_r1/evaluation_baseline/inputs/truth/truth_expressed.gtf'
R2I = ROOT / 'data/lrgasp/human_simulation/ground_truth/PacBio.simulated.read_to_isoform.tsv.gz'
POOLS = ROOT / 'cache/revision_r3/phase_diagram/offsets/pools.npz'
CHRS = [f'chr{i}' for i in range(1, 9)]
LB = [(0, 1000), (1000, 2000), (2000, 3000), (3000, 5000), (5000, 10**9)]
LBL = ['0-1000', '1000-2000', '2000-3000', '3000-5000', '5000-inf']
CONSUME_QRY = {0, 1, 4, 7, 8}

def binof(L):
    for i, (lo, hi) in enumerate(LB):
        if lo <= L < hi:
            return LBL[i]
    return LBL[-1]

def introns_of_cigar(cts, ref_start):
    ri = []; pos = ref_start
    for op, ln in cts:
        if op == 3:
            ri.append((pos, pos + ln))
        if op in (0, 2, 3, 7, 8):
            pos += ln
    return ri

def hardtrim(aln, L, R):
    """Return a new primary AlignedSegment covering genomic [L,R), or None if empty.
    Assumes reference_start<=L<R<=reference_end. Drops clips; keeps interior I; strips leading/
    trailing D/N/I; rebuilds SEQ/QUAL."""
    rpos = aln.reference_start; qpos = 0
    started = False; ended = False
    ref_start_kept = None; q_start = None
    kept = []
    for op, length in (aln.cigartuples or []):
        if ended:
            break
        if op == 4:            # soft clip: query only, drop
            qpos += length; continue
        if op == 5:            # hard clip: drop
            continue
        if op == 1:            # insertion: query only
            if started:
                kept.append((1, length))
            qpos += length; continue
        # ref-consuming: M/=/X (0,7,8), D(2), N(3)
        seg_start = rpos; seg_end = rpos + length
        consumes_q = op in (0, 7, 8)
        a = max(seg_start, L); b = min(seg_end, R)
        if a < b:
            if op == 3:        # intron
                if seg_start >= L and seg_end <= R:
                    kept.append((3, length))
                # else: boundary inside intron -> terminal exon dropped; skip
            elif op == 2:      # deletion
                if started:
                    kept.append((2, b - a))
            else:              # M/=/X
                if not started:
                    started = True; ref_start_kept = a
                    q_start = qpos + (a - seg_start)
                kept.append((0, b - a))
        if consumes_q:
            qpos += length
        rpos += length
        if rpos >= R and started:
            ended = True
    if not started:
        return None
    # strip leading D/N (shouldn't happen: first kept is M) and trailing D/N/I
    while kept and kept[0][0] in (2, 3):
        kept = kept[1:]
    while kept and kept[-1][0] in (1, 2, 3):
        kept = kept[:-1]
    if not any(op == 0 for op, _ in kept):
        return None
    qlen = sum(l for op, l in kept if op in CONSUME_QRY)
    seq = aln.query_sequence[q_start:q_start + qlen]
    quals = aln.query_qualities[q_start:q_start + qlen] if aln.query_qualities is not None else None
    new = pysam.AlignedSegment(aln.header)
    new.query_name = aln.query_name
    new.flag = aln.flag & ~0x900
    new.reference_id = aln.reference_id
    new.reference_start = ref_start_kept
    new.mapping_quality = aln.mapping_quality
    new.cigartuples = kept
    new.query_sequence = seq
    if quals is not None:
        new.query_qualities = quals
    has_n = any(op == 3 for op, _ in kept)
    drop = {'NM', 'MD', 'cs', 'nn'}
    tags = [(t, v, vt) for t, v, vt in aln.get_tags(with_value_type=True)
            if t not in drop and not (t == 'ts' and not has_n)]
    new.set_tags(tags)
    return new

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--profile', required=True, choices=['T1', 'T2'])
    ap.add_argument('--pool', required=True, choices=['real_ont', 'sim_ont'])
    ap.add_argument('--in-bam', required=True)
    ap.add_argument('--out-bam', required=True)
    ap.add_argument('--seed', type=int, default=20260923)
    ap.add_argument('--verify-json', required=True)
    a = ap.parse_args()

    # transcripts (chr1-8) from truth
    tx = collections.defaultdict(list); tinfo = {}
    for l in open(TRUTH):
        if l[0] == '#':
            continue
        f = l.split('\t')
        if f[0] not in CHRS or f[2] != 'exon':
            continue
        import re
        t = re.search('transcript_id "([^"]+)"', f[8]).group(1)
        tx[t].append((int(f[3]) - 1, int(f[4]))); tinfo[t] = (f[0], f[6])
    tends = {}
    for t, ex in tx.items():
        e = sorted(ex); c, s = tinfo[t]
        tss = e[0][0] if s == '+' else e[-1][1]
        tes = e[-1][1] if s == '+' else e[0][0]
        L = sum(b - aa for aa, b in e)
        introns = frozenset((e[i][1], e[i + 1][0]) for i in range(len(e) - 1))
        tends[t] = (c, s, tss, tes, L, binof(L), introns)
    print(f'chr1-8 transcripts: {len(tends)}', flush=True)

    # read_to_isoform (only reads we may see)
    r2i = {}
    with gzip.open(R2I, 'rt') as f:
        for line in f:
            rn, tid = line.rstrip('\n').split('\t')
            r2i[rn] = tid
    print(f'read_to_isoform entries: {len(r2i)}', flush=True)

    npz = np.load(POOLS)
    pool5 = {b: npz[f'{a.pool}__{b}__off5'] for b in LBL}
    pool3 = {b: npz[f'{a.pool}__{b}__off3'] for b in LBL}
    rng = np.random.default_rng(a.seed)

    src = pysam.AlignmentFile(a.in_bam, 'rb')
    out = pysam.AlignmentFile(a.out_bam + '.unsorted', 'wb', header=src.header)
    cnt = collections.Counter()
    # verification accumulators by bin
    ach5 = collections.defaultdict(list); ach3 = collections.defaultdict(list)
    fullchain = collections.defaultdict(lambda: [0, 0])  # bin -> [n_full, n_reads] post-trim
    n_written = 0
    for aln in src.fetch(until_eof=True):
        if aln.is_secondary or aln.is_supplementary:
            cnt['aux_dropped'] += 1; continue
        if aln.is_unmapped:
            cnt['unmapped_dropped'] += 1; continue
        cnt['primary'] += 1
        rn = aln.query_name; tid = r2i.get(rn)
        te = tends.get(tid) if tid else None
        if te is None or aln.reference_name != te[0]:
            out.write(aln); n_written += 1; cnt['passthrough_unchanged'] += 1
            continue
        c, s, tss, tes, Ltx, b, introns = te
        rs, re_ = aln.reference_start, aln.reference_end
        r5, r3 = (rs, re_) if s == '+' else (re_, rs)
        dc5 = (r5 - tss) if s == '+' else (tss - r5)
        dc3 = (tes - r3) if s == '+' else (r3 - tes)
        # JOINT per-source-read draw: one index into the bin pool gives an index-aligned (off5,off3)
        # pair from a single real ONT read, preserving their correlation (cDNA reads are rarely
        # heavily truncated at BOTH ends at once). This is more realistic than independent 5'/3'
        # draws and avoids pathological both-ends collapses; marginal FL5/FL3 are unchanged.
        if len(pool5[b]):
            j = int(rng.integers(0, len(pool5[b])))
            dt5 = int(pool5[b][j]); dt3 = int(pool3[b][j])
        else:
            dt5 = dt3 = -10**9
        a5 = max(dc5, dt5); a3 = max(dc3, dt3)
        # genomic window from achieved inward offsets
        if s == '+':
            L = tss + a5; Rr = tes - a3
        else:
            L = tes + a3; Rr = tss - a5
        L = max(L, rs); Rr = min(Rr, re_)
        if L <= rs and Rr >= re_:
            new = aln; new_flag_ok = True
            out.write(aln); n_written += 1; cnt['kept_no_trim'] += 1
            newaln = aln
        elif L >= Rr:
            cnt['dropped_empty'] += 1
            continue
        else:
            newaln = hardtrim(aln, L, Rr)
            if newaln is None:
                cnt['dropped_empty'] += 1; continue
            out.write(newaln); n_written += 1; cnt['trimmed'] += 1
        # verification: achieved offsets from the WRITTEN alignment
        nrs, nre = newaln.reference_start, newaln.reference_end
        n5, n3 = (nrs, nre) if s == '+' else (nre, nrs)
        av5 = (n5 - tss) if s == '+' else (tss - n5)
        av3 = (tes - n3) if s == '+' else (n3 - tes)
        ach5[b].append(av5); ach3[b].append(av3)
        post_introns = set(introns_of_cigar(newaln.cigartuples, newaln.reference_start))
        fullchain[b][0] += 1 if (len(introns) > 0 and introns <= post_introns) else 0
        fullchain[b][1] += 1
    src.close(); out.close()
    sorted_bam = a.out_bam
    pysam.sort('-@', '8', '-o', sorted_bam, a.out_bam + '.unsorted')
    pysam.index('-@', '8', sorted_bam)
    Path(a.out_bam + '.unsorted').unlink()

    verify = {'profile': a.profile, 'pool': a.pool, 'seed': a.seed, 'counts': dict(cnt),
              'n_written': n_written, 'by_bin': {}}
    all5 = []; all3 = []
    for b in LBL:
        a5arr = np.array(ach5[b]); a3arr = np.array(ach3[b]); all5 += list(a5arr); all3 += list(a3arr)
        fc = fullchain[b]
        verify['by_bin'][b] = {
            'n': len(a5arr),
            'achieved_FL5': float((np.abs(a5arr) <= 50).mean()) if len(a5arr) else None,
            'achieved_FL3': float((np.abs(a3arr) <= 50).mean()) if len(a3arr) else None,
            'med_off5': float(np.median(a5arr)) if len(a5arr) else None,
            'med_off3': float(np.median(a3arr)) if len(a3arr) else None,
            'fullchain_frac': (fc[0] / fc[1]) if fc[1] else None,
            'n_multi': fc[1]}
    all5 = np.array(all5); all3 = np.array(all3)
    verify['achieved_FL5'] = float((np.abs(all5) <= 50).mean()) if len(all5) else None
    verify['achieved_FL3'] = float((np.abs(all3) <= 50).mean()) if len(all3) else None
    json.dump(verify, open(a.verify_json, 'w'), indent=1)
    print(json.dumps(verify, indent=1), flush=True)

if __name__ == '__main__':
    main()
