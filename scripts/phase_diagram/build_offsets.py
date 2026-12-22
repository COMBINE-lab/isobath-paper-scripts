"""Part C step 1: per-read signed 5'/3' offset pools (inward positive) by transcript length bin.

Gene set (same as cache/revision_r3/ont_review/fl_real_vs_sim.py): single-transcript multi-exon
protein-coding genes (GENCODE v38 basic / data/wtc11/annotation.gtf) whose annotated TSS is within
50 bp of a WTC11 CAGE peak AND TES within 50 bp of a PolyASite cluster (reliable real-data ends).
Here we use ALL qualifying genes (not a random 3000), cap reads/gene.

For each primary MAPQ>=10 spliced read whose introns are all introns of the transcript (compatible):
  off5 = inward-positive signed genomic distance from annotated TSS to the read 5' end
       = (r5 - tss) if '+' else (tss - r5)
  off3 = inward-positive signed genomic distance from annotated TES to the read 3' end
       = (tes - r3) if '+' else (r3 - tes)
  Ln  = transcript exonic length (sum of exon lengths), binned by LB.

Pools dumped as npz: for each profile (real_ont, sim_ont), off5[bin], off3[bin] arrays.
These are the resampling pools consumed by build_reads.py (T1 real-ONT-like, T2 sim-ONT-like).
"""
import re, random, collections, json, sys, bisect
import numpy as np, pysam

R = '/scratch1/txp-discovery-recomb2027/'
random.seed(20260923)
CAP = int(sys.argv[1]) if len(sys.argv) > 1 else 200
LB = [(0, 1000), (1000, 2000), (2000, 3000), (3000, 5000), (5000, 10**9)]
LBL = ['0-1000', '1000-2000', '2000-3000', '3000-5000', '5000-inf']

def binof(L):
    for i, (lo, hi) in enumerate(LB):
        if lo <= L < hi:
            return LBL[i]
    return LBL[-1]

tx = collections.defaultdict(list); info = {}; gene_tx = collections.defaultdict(set)
for l in open(R + 'data/wtc11/annotation.gtf'):
    if l[0] == '#':
        continue
    f = l.split('\t')
    if f[2] != 'exon' or 'gene_type "protein_coding"' not in f[8]:
        continue
    t = re.search('transcript_id "([^"]+)"', f[8]).group(1)
    g = re.search('gene_id "([^"]+)"', f[8]).group(1)
    tx[t].append((int(f[3]) - 1, int(f[4]))); info[t] = (f[0], f[6]); gene_tx[g].add(t)

def load_bed(p):
    d = collections.defaultdict(list)
    for l in open(p):
        f = l.split('\t'); d[(f[0], f[5].strip())].append((int(f[1]) + int(f[2])) // 2)
    for k in d:
        d[k].sort()
    return d

cage = load_bed(R + 'data/wtc11/orthogonal/cage_peaks.bed')
pa = load_bed(R + 'data/wtc11/orthogonal/polya_sites.bed')

def near(d, k, x, tol=50):
    a = d.get(k, []); i = bisect.bisect_left(a, x - tol); return i < len(a) and a[i] <= x + tol

genes = []
for g, ts in gene_tx.items():
    if len(ts) != 1:
        continue
    t = next(iter(ts)); e = sorted(tx[t])
    if len(e) < 2:
        continue
    c, s = info[t]
    tss = e[0][0] if s == '+' else e[-1][1]
    tes = e[-1][1] if s == '+' else e[0][0]
    if near(cage, (c, s), tss) and near(pa, (c, s), tes):
        genes.append((t, c, s, e, tss, tes, sum(b - a for a, b in e)))
print(f'qualifying genes: {len(genes)}', flush=True)

BAMS = {'real_ont': 'data/wtc11/aln/ont.bam',
        'sim_ont': 'data/lrgasp/human_simulation/aln/human.ONT.sim.splice_ub.bam'}
summary = {'n_genes': len(genes), 'cap_reads_per_gene': CAP, 'profiles': {}}
np_out = {}
for name, p in BAMS.items():
    bam = pysam.AlignmentFile(R + p)
    pool5 = collections.defaultdict(list); pool3 = collections.defaultdict(list)
    fl5 = collections.defaultdict(lambda: [0, 0]); fl3 = collections.defaultdict(lambda: [0, 0])
    ntot = 0
    for t, c, s, e, tss, tes, L in genes:
        b = binof(L)
        introns = {(e[i][1], e[i + 1][0]) for i in range(len(e) - 1)}
        n = 0
        for r in bam.fetch(c, e[0][0], e[-1][1]):
            if r.is_secondary or r.is_supplementary or r.mapping_quality < 10:
                continue
            ri = set(); pos = r.reference_start
            for op, ln in r.cigartuples:
                if op == 3:
                    ri.add((pos, pos + ln))
                if op in (0, 2, 3, 7, 8):
                    pos += ln
            if not ri or not ri <= introns:
                continue
            a, bb = r.reference_start, r.reference_end
            r5, r3 = (a, bb) if s == '+' else (bb, a)
            o5 = (r5 - tss) if s == '+' else (tss - r5)
            o3 = (tes - r3) if s == '+' else (r3 - tes)
            pool5[b].append(o5); pool3[b].append(o3)
            fl5[b][0] += abs(o5) <= 50; fl5[b][1] += 1
            fl3[b][0] += abs(o3) <= 50; fl3[b][1] += 1
            n += 1; ntot += 1
            if n >= CAP:
                break
    prof = {'n_reads': ntot, 'by_bin': {}}
    for b in LBL:
        arr5 = np.array(pool5[b], dtype=np.int32); arr3 = np.array(pool3[b], dtype=np.int32)
        np_out[f'{name}__{b}__off5'] = arr5
        np_out[f'{name}__{b}__off3'] = arr3
        prof['by_bin'][b] = {'n': len(arr5),
                             'FL5': (fl5[b][0] / fl5[b][1]) if fl5[b][1] else None,
                             'FL3': (fl3[b][0] / fl3[b][1]) if fl3[b][1] else None,
                             'med5': float(np.median(arr5)) if len(arr5) else None,
                             'med3': float(np.median(arr3)) if len(arr3) else None}
    # marginal FL
    a5 = np.concatenate([np_out[f'{name}__{b}__off5'] for b in LBL])
    a3 = np.concatenate([np_out[f'{name}__{b}__off3'] for b in LBL])
    prof['FL5'] = float((np.abs(a5) <= 50).mean()); prof['FL3'] = float((np.abs(a3) <= 50).mean())
    summary['profiles'][name] = prof
    print(name, 'nreads', ntot, 'FL5', round(prof['FL5'], 3), 'FL3', round(prof['FL3'], 3), flush=True)
    for b in LBL:
        bb = prof['by_bin'][b]
        print('   ', b, 'n', bb['n'], 'FL5', round(bb['FL5'], 3) if bb['FL5'] else None,
              'FL3', round(bb['FL3'], 3) if bb['FL3'] else None, flush=True)

OUT = R + 'cache/revision_r3/phase_diagram/offsets/'
np.savez(OUT + 'pools.npz', **np_out)
json.dump(summary, open(OUT + 'pools_summary.json', 'w'), indent=1)
print('wrote', OUT + 'pools.npz', flush=True)
