#!/usr/bin/env python3
"""Prepare cross-species datasets (Fly, Zebrafish, Mouse) from /scratch1/rob/splice-bench/
into cache/revision_r4/cross_species/ so all downstream assembly & evaluation runs sandboxed.

Prepares:
  - Fly (D. melanogaster BDGP6.54):       fly.hifi, fly.ns_cdna
  - Zebrafish (D. rerio GRCz11):          zebrafish.hifi, zebrafish.ns_cdna
  - Mouse (M. musculus GRCm39 / vM39):    mouse.hifi, mouse.ns_cdna
  - Mouse real experimental:              mouse.pacbio_flnc, mouse.cdna_r10, mouse.drna004

For each species:
  - Copies genome.fa, genome.fa.fai, annotation.gtf, held80.gtf into cache/revision_r4/cross_species/ref/<sp>/
  - Aligns reads with minimap2 (splice:hq for HiFi/PacBio, splice -k14 for ONT cDNA, splice -uf -k14 for dRNA)
    sorted & indexed with samtools.
  - Builds truth_expressed.gtf (reads >= 1) and truth_ge5.gtf (reads >= 5) for simulated sets.
"""
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

ROOT = Path('/scratch1/txp-discovery-recomb2027')
SB = Path('/scratch1/rob/splice-bench')
OUT = ROOT / 'cache/revision_r4/cross_species'
MINIMAP2 = ROOT / 'env/mm/lr/bin/minimap2'
SAMTOOLS = ROOT / 'env/mm/lr/bin/samtools'
THREADS = 16

TID_RE = re.compile(r'transcript_id "([^"]+)"')


def copy_ref(sp: str):
    dst = OUT / 'ref' / sp
    dst.mkdir(parents=True, exist_ok=True)
    src = SB / 'ref' / sp
    for fname in ['genome.fa', 'genome.fa.fai', 'annotation.gtf', 'held80.gtf']:
        s, d = src / fname, dst / fname
        if not d.exists():
            print(f'[COPY] {sp}/{fname} ({s.stat().st_size / 1e6:.1f} MB)', flush=True)
            shutil.copy2(s, d)
    # Keep only standard + / - strand exons/transcripts for clean GTF compatibility if any '.' strand exists
    return dst


def align_reads(reads: Path, genome: Path, bam: Path, mode: str):
    if bam.exists() and Path(str(bam) + '.bai').exists():
        print(f'[SKIP] {bam.name} already aligned', flush=True)
        return
    bam.parent.mkdir(parents=True, exist_ok=True)
    tmp_bam = bam.with_suffix('.tmp.bam')
    if mode == 'hifi':
        mm_args = [str(MINIMAP2), '-ax', 'splice:hq', '-t', str(THREADS), '--MD', str(genome), str(reads)]
    elif mode == 'ont_cdna':
        mm_args = [str(MINIMAP2), '-ax', 'splice', '-k14', '-t', str(THREADS), '--MD', str(genome), str(reads)]
    elif mode == 'ont_drna':
        mm_args = [str(MINIMAP2), '-ax', 'splice', '-uf', '-k14', '-t', str(THREADS), '--MD', str(genome), str(reads)]
    else:
        raise ValueError(mode)
    t0 = time.time()
    p1 = subprocess.Popen(mm_args, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p2 = subprocess.Popen([str(SAMTOOLS), 'sort', '-@', '8', '-o', str(tmp_bam), '-'], stdin=p1.stdout)
    p1.stdout.close()
    rc2 = p2.wait()
    rc1 = p1.wait()
    if rc1 != 0 or rc2 != 0:
        raise RuntimeError(f'Alignment failed for {reads}: mm2={rc1}, sort={rc2}')
    tmp_bam.rename(bam)
    subprocess.run([str(SAMTOOLS), 'index', '-@', '8', str(bam)], check=True)
    print(f'[ALIGN] {bam.name} ({time.time()-t0:.1f}s, {bam.stat().st_size/1e6:.1f} MB)', flush=True)


def build_truth_gtfs(sp: str, tech: str, ann_gtf: Path, counts_tsv: Path, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    t1 = out_dir / f'{sp}.{tech}.truth_ge1.gtf'
    t5 = out_dir / f'{sp}.{tech}.truth_ge5.gtf'
    c_dst = out_dir / f'{sp}.{tech}.counts.tsv'
    if not c_dst.exists():
        shutil.copy2(counts_tsv, c_dst)
    if t1.exists() and t5.exists():
        return
    df = pd.read_csv(counts_tsv, sep='\t')
    ge1 = set(df.loc[df['reads'] >= 1, 'transcript'].astype(str))
    ge5 = set(df.loc[df['reads'] >= 5, 'transcript'].astype(str))
    n1, n5 = 0, 0
    with ann_gtf.open() as fin, t1.open('w') as f1, t5.open('w') as f5:
        for line in fin:
            if line.startswith('#'):
                continue
            parts = line.split('\t', 9)
            if len(parts) < 9 or parts[2] not in ('transcript', 'exon') or parts[6] not in ('+', '-'):
                continue
            m = TID_RE.search(parts[8])
            if not m:
                continue
            tid = m.group(1)
            if tid in ge1:
                f1.write(line)
                if parts[2] == 'transcript':
                    n1 += 1
            if tid in ge5:
                f5.write(line)
                if parts[2] == 'transcript':
                    n5 += 1
    print(f'[TRUTH] {sp}.{tech}: ge1={n1} tx, ge5={n5} tx', flush=True)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    sim_jobs = [
        ('fly', 'hifi', 'hifi'),
        ('fly', 'ns_cdna', 'ont_cdna'),
        ('zebrafish', 'hifi', 'hifi'),
        ('zebrafish', 'ns_cdna', 'ont_cdna'),
        ('mouse', 'hifi', 'hifi'),
        ('mouse', 'ns_cdna', 'ont_cdna'),
    ]
    refs = {}
    for sp in ['fly', 'zebrafish', 'mouse']:
        refs[sp] = copy_ref(sp)

    for sp, tech, mode in sim_jobs:
        reads = SB / 'full/reads' / f'{sp}.{tech}.fa'
        bam = OUT / 'bams' / f'{sp}.{tech}.bam'
        align_reads(reads, refs[sp] / 'genome.fa', bam, mode)
        build_truth_gtfs(sp, tech, refs[sp] / 'annotation.gtf', SB / 'full/truth' / f'{sp}.{tech}.counts.tsv', OUT / 'truth')

    # Real experimental mouse reads
    real_mouse = [
        ('mouse.pacbio_flnc', SB / 'reads/mouse.pacbio_flnc.fq', 'hifi'),
        ('mouse.cdna_r10', SB / 'reads/mouse.cdna_r10.fq', 'ont_cdna'),
        ('mouse.drna004', SB / 'reads/mouse.drna004.fq', 'ont_drna'),
    ]
    for name, reads, mode in real_mouse:
        bam = OUT / 'bams' / f'{name}.bam'
        align_reads(reads, refs['mouse'] / 'genome.fa', bam, mode)

    print('\n[DONE] All cross-species datasets prepared in', OUT, flush=True)


if __name__ == '__main__':
    main()
