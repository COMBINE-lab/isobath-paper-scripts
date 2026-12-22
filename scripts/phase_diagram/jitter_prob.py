#!/usr/bin/env python3
"""Part C step 3: annotation-error jitter with per-end probability E.

Each transcript's 5' and 3' terminal boundary is INDEPENDENTLY displaced with probability E by an
offset drawn from the empirical CAGE/PolyASite arrays (emp_d5 for 5', emp_d3 for 3') RESTRICTED to
|offset| > 50 bp; with probability 1-E the end is left unchanged. Sign is transcription-oriented
(positive = real end downstream of annotated end), applied and clamped exactly as jitter_gtf.py:
internal exon structure (intron chains) untouched; terminal exons kept >=1 bp, never crossing the
adjacent splice site or genome bounds. seed 20260923. Records the achieved fraction of ends moved
>50 bp (5', 3', either).

E=0 leaves every end unchanged (control). This is the analogue of jitter_gtf.py's J-emp restricted
to the >50 bp tail and gated by a per-end Bernoulli(E).
"""
import argparse, re, json, gzip
import numpy as np

ROOT = '/scratch1/txp-discovery-recomb2027'
FAI = f'{ROOT}/data/refs/GRCh38.primary_assembly.genome.fa.fai'
EMPD = f'{ROOT}/cache/revision_r3/end_jitter'

def chromlens():
    d = {}
    for line in open(FAI):
        a = line.split('\t'); d[a[0]] = int(a[1])
    return d

def opener(path, mode):
    return gzip.open(path, mode + 't') if path.endswith('.gz') else open(path, mode)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--in', dest='inp', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--prob', type=float, required=True)
    ap.add_argument('--seed', type=int, default=20260923)
    ap.add_argument('--stats', required=True)
    a = ap.parse_args()
    CL = chromlens()
    rng = np.random.default_rng(a.seed)
    d5all = np.load(f'{EMPD}/emp_d5.npy'); d3all = np.load(f'{EMPD}/emp_d3.npy')
    d5arr = d5all[np.abs(d5all) > 50]; d3arr = d3all[np.abs(d3all) > 50]
    E = a.prob
    n_tx = 0; n_mono = 0; n_multi = 0; n_reverted = 0
    moved5_gt50 = 0; moved3_gt50 = 0; moved_either_gt50 = 0
    drew5 = 0; drew3 = 0
    shifts5 = []; shifts3 = []
    fout = opener(a.out, 'w')

    def draw_end(arr):
        # returns (offset, drew_bool)
        if E > 0 and rng.random() < E:
            return float(arr[rng.integers(0, len(arr))]), True
        return 0.0, False

    def flush(buf):
        nonlocal n_tx, n_mono, n_multi, n_reverted, moved5_gt50, moved3_gt50, moved_either_gt50, drew5, drew3
        if not buf:
            return
        exon_idx = [i for i, f in enumerate(buf) if f[2] == 'exon']
        if not exon_idx:
            for f in buf:
                fout.write('\t'.join(f))
            return
        n_tx += 1
        strand = buf[exon_idx[0]][6]; chrom = buf[exon_idx[0]][0]
        clen = CL.get(chrom, 10**12)
        li = min(exon_idx, key=lambda i: int(buf[i][3]))
        ri = max(exon_idx, key=lambda i: int(buf[i][4]))
        Ls = int(buf[li][3]); Le = int(buf[li][4])
        Rs = int(buf[ri][3]); Re = int(buf[ri][4])
        mono = (li == ri)
        d5, dr5 = draw_end(d5arr); d3, dr3 = draw_end(d3arr)
        if dr5:
            drew5 += 1
        if dr3:
            drew3 += 1
        # apply shift only to ends that were actually drawn; clamp only a moved boundary so an
        # undrawn end (and the E=0 control) is byte-identical to the input.
        if strand == '+':
            new_ls = int(round(Ls + d5)) if dr5 else Ls
            new_re = int(round(Re + d3)) if dr3 else Re
        else:
            new_ls = int(round(Ls - d3)) if dr3 else Ls
            new_re = int(round(Re - d5)) if dr5 else Re
        if new_ls != Ls:
            new_ls = max(1, min(new_ls, Le - 1))
        if new_re != Re:
            new_re = max(Rs + 1, min(new_re, clen))
        if mono:
            if new_re - new_ls < 1:
                new_ls = Ls; new_re = Re; n_reverted += 1
            n_mono += 1
        else:
            n_multi += 1
        if new_ls == Ls and new_re == Re:
            for f in buf:
                fout.write('\t'.join(f))
            return
        sh_ls = new_ls - Ls; sh_re = new_re - Re
        if strand == '+':
            a5 = sh_ls; a3 = sh_re
        else:
            a5 = -sh_re; a3 = -sh_ls
        shifts5.append(a5); shifts3.append(a3)
        if abs(a5) > 50:
            moved5_gt50 += 1
        if abs(a3) > 50:
            moved3_gt50 += 1
        if abs(a5) > 50 or abs(a3) > 50:
            moved_either_gt50 += 1
        buf[li][3] = str(new_ls); buf[ri][4] = str(new_re)
        if buf[0][2] == 'transcript':
            buf[0][3] = str(min(int(buf[i][3]) for i in exon_idx))
            buf[0][4] = str(max(int(buf[i][4]) for i in exon_idx))
        for f in buf:
            fout.write('\t'.join(f))

    buf = []
    with opener(a.inp, 'r') as fin:
        for line in fin:
            if line[0] == '#':
                if not buf:
                    fout.write(line)
                else:
                    flush(buf); buf = []; fout.write(line)
                continue
            f = line.split('\t')
            if len(f) < 9:
                fout.write(line); continue
            feat = f[2]
            if feat == 'gene':
                flush(buf); buf = []; fout.write(line)
            elif feat == 'transcript':
                flush(buf); buf = [f]
            else:
                buf.append(f)
        flush(buf)
    fout.close()
    s5 = np.array(shifts5); s3 = np.array(shifts3)
    stats = dict(prob=E, seed=a.seed, inp=a.inp, out=a.out, n_tx=n_tx, n_mono=n_mono, n_multi=n_multi,
                 n_monoexon_reverted=n_reverted, n_drew5=drew5, n_drew3=drew3,
                 frac5_drawn=drew5 / n_tx if n_tx else 0, frac3_drawn=drew3 / n_tx if n_tx else 0,
                 frac5_moved_gt50=moved5_gt50 / n_tx if n_tx else 0,
                 frac3_moved_gt50=moved3_gt50 / n_tx if n_tx else 0,
                 frac_either_moved_gt50=moved_either_gt50 / n_tx if n_tx else 0,
                 mean_abs_shift5=float(np.abs(s5).mean()) if len(s5) else 0,
                 mean_abs_shift3=float(np.abs(s3).mean()) if len(s3) else 0)
    json.dump(stats, open(a.stats, 'w'), indent=2)
    print(json.dumps(stats, indent=2))

if __name__ == '__main__':
    main()
