#!/usr/bin/env python3
"""Evaluate isobath's generative pre-mRNA model and decoupled noise calibration on real human
K562 chromatin-associated nascent ONT direct RNA (Drexler et al., PRJNA507789 / SRR15529844,
nano-COP).
"""
from __future__ import annotations

import collections
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

ROOT = Path(os.environ.get('TXP_ROOT', '/scratch1/txp-discovery-recomb2027'))
ISOBATH = Path(os.environ.get('ISOBATH_BIN', '/scratch1/isobath/target/release/isobath'))
OUT_DIR = Path(os.environ.get('OUT_DIR', str(ROOT / 'cache/v05_benchmarks')))
OUT_DIR.mkdir(parents=True, exist_ok=True)
MINIMAP2 = Path(os.environ.get('MINIMAP2_BIN', str(ROOT / 'env/mm/lr/bin/minimap2')))
SAMTOOLS = Path(os.environ.get('SAMTOOLS_BIN', str(ROOT / 'env/mm/lr/bin/samtools')))
GENOME = ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa'
ANN_HUMAN = ROOT / 'data/wtc11/annotation.gtf'
POLYA_BED = ROOT / 'data/wtc11/orthogonal/polya_sites.bed'
WORK = ROOT / 'cache/premrna_eval'
FASTQ = WORK / 'SRR15529844_1.fastq.gz'
BAM = WORK / 'SRR15529844.grch38.bam'
THREADS = int(os.environ.get('THREADS', '16'))

sys.path.insert(0, str(ROOT / 'python'))
sys.path.insert(0, str(ROOT / 'scripts'))
from run_tusco_uhrr import TUSCO_DIR, evaluate_tusco, load_gtf_transcripts, load_tusco_genes

CANON_FWD = {('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')}
CANON_REV = {('CT', 'AC'), ('CT', 'GC'), ('GT', 'AT')}


def align_if_needed():
    if BAM.exists() and Path(str(BAM) + '.bai').exists():
        print(f"Using existing aligned BAM: {BAM}", flush=True)
        return
    print(f"Aligning {FASTQ.name} to GRCh38 with minimap2 -ax splice -uf -k14 ...", flush=True)
    t0 = time.perf_counter()
    p1 = subprocess.Popen(
        [str(MINIMAP2), '-ax', 'splice', '-uf', '-k14', '-t', str(THREADS), '--secondary=no', str(GENOME), str(FASTQ)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    )
    p2 = subprocess.Popen(
        [str(SAMTOOLS), 'sort', '-@', '8', '-o', str(BAM), '-'],
        stdin=p1.stdout, stderr=subprocess.PIPE,
    )
    p1.stdout.close()
    _, err2 = p2.communicate()
    p1.wait()
    if p1.returncode != 0 or p2.returncode != 0:
        raise RuntimeError(f"Alignment failed: mm2={p1.returncode} samtools={p2.returncode}\n{err2.decode()}")
    subprocess.run([str(SAMTOOLS), 'index', '-@', '8', str(BAM)], check=True)
    print(f"Aligned and indexed in {time.perf_counter() - t0:.1f}s", flush=True)


def bam_premrna_stats(bam_path: Path, ann_introns_by_cs: dict):
    """Measure primary mapped, spliced vs unspliced, and reads spanning annotated intron boundaries."""
    n_prim = n_spliced = n_unspliced = n_ir_read = 0
    with pysam.AlignmentFile(bam_path, 'rb') as f:
        for r in f.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            n_prim += 1
            blocks = r.get_blocks()
            if len(blocks) > 1:
                n_spliced += 1
            else:
                n_unspliced += 1
            strand = '-' if r.is_reverse else '+'
            introns = ann_introns_by_cs.get((r.reference_name, strand))
            if introns is not None and len(introns) > 0:
                starts, ends = introns
                hit = False
                for bs, be in blocks:
                    i0 = int(np.searchsorted(starts, bs, side='right'))
                    if i0 < len(starts) and starts[i0] < be:
                        hit = True
                        break
                    j0 = int(np.searchsorted(ends, bs, side='right'))
                    if j0 < len(ends) and ends[j0] < be:
                        hit = True
                        break
                if hit:
                    n_ir_read += 1
    return {
        'primary_mapped': n_prim,
        'spliced_reads': n_spliced,
        'unspliced_reads': n_unspliced,
        'unspliced_frac': round(n_unspliced / max(1, n_prim), 4),
        'intron_crossing_reads': n_ir_read,
        'intron_crossing_frac': round(n_ir_read / max(1, n_prim), 4),
    }


def load_polya_sites(bed_path: Path):
    by_cs = collections.defaultdict(list)
    with open(bed_path) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 6:
                continue
            by_cs[(p[0], p[5])].append((int(p[1]) + int(p[2])) // 2)
    return {k: np.array(sorted(v), dtype=np.int64) for k, v in by_cs.items()}


def near_polya(sites, chrom: str, strand: str, pos: int, tol: int = 50) -> bool:
    arr = sites.get((chrom, strand))
    if arr is None or len(arr) == 0:
        return False
    idx = np.searchsorted(arr, pos)
    if idx < len(arr) and abs(int(arr[idx]) - pos) <= tol:
        return True
    if idx > 0 and abs(int(arr[idx - 1]) - pos) <= tol:
        return True
    return False


def eval_nanocop_gtf(gtf_path: Path, ann_ics: set, ann_introns_pairs_by_cs: dict, polya_sites: dict, fa: pysam.FastaFile):
    txs = load_gtf_transcripts(gtf_path)
    mono = ann_me = ann_pa = nov_me = nov_ir = nov_non_ir = nov_pa = nov_ir_pa = nov_canon_ok = nov_canon_tot = 0
    valid_refs = set(fa.references)
    for _, rec in txs.items():
        if not rec['introns']:
            mono += 1
            continue
        ck = (rec['chrom'], rec['strand'], rec['introns'])
        pos3 = rec['end'] if rec['strand'] == '+' else rec['start']
        has_pa = near_polya(polya_sites, rec['chrom'], rec['strand'], pos3, tol=50)
        if ck in ann_ics:
            ann_me += 1
            ann_pa += int(has_pa)
        else:
            nov_me += 1
            nov_pa += int(has_pa)
            is_ir = False
            pairs = ann_introns_pairs_by_cs.get((rec['chrom'], rec['strand']))
            if pairs is not None:
                d_arr, a_arr = pairs
                for es, ee in rec['exons']:
                    i0 = int(np.searchsorted(d_arr, es, side='left'))
                    while i0 < len(d_arr) and d_arr[i0] < ee:
                        if a_arr[i0] <= ee:
                            is_ir = True
                            break
                        i0 += 1
                    if is_ir:
                        break
            if is_ir:
                nov_ir += 1
                nov_ir_pa += int(has_pa)
            else:
                nov_non_ir += 1
            if rec['chrom'] in valid_refs:
                ok_all = True
                for s, e in rec['introns']:
                    if s < 1 or e - s < 3:
                        ok_all = False
                        break
                    d = fa.fetch(rec['chrom'], s - 1, s + 1).upper()
                    a = fa.fetch(rec['chrom'], e - 2, e).upper()
                    motifs = CANON_FWD if rec['strand'] == '+' else CANON_REV
                    if (d, a) not in motifs:
                        ok_all = False
                        break
                nov_canon_tot += 1
                nov_canon_ok += int(ok_all)
    return {
        'mono': mono,
        'ann_me': ann_me,
        'ann_polya': round(ann_pa / ann_me, 4) if ann_me else 0.0,
        'nov_me': nov_me,
        'nov_ir': nov_ir,
        'nov_non_ir': nov_non_ir,
        'nov_ir_frac': round(nov_ir / nov_me, 4) if nov_me else 0.0,
        'nov_polya': round(nov_pa / nov_me, 4) if nov_me else 0.0,
        'nov_ir_polya': round(nov_ir_pa / nov_ir, 4) if nov_ir else 0.0,
        'nov_canon': round(nov_canon_ok / nov_canon_tot, 4) if nov_canon_tot else 0.0,
    }


CONFIGS = [
    ('pre_mrna_off', ['--pre-mrna-model', 'false']),
    ('default',      []),
]


def main():
    align_if_needed()

    print("Loading GENCODE annotation & TUSCO controls...", flush=True)
    ann_all = load_gtf_transcripts(ANN_HUMAN)
    ann_ics = {(r['chrom'], r['strand'], r['introns']) for r in ann_all.values() if r['introns']}
    introns_set = collections.defaultdict(set)
    for r in ann_all.values():
        for d, a in r['introns']:
            introns_set[(r['chrom'], r['strand'])].add((d, a))
    ann_introns_by_cs = {}
    ann_introns_pairs_by_cs = {}
    for k, s in introns_set.items():
        ds = np.array(sorted({d - 1 for d, _ in s}), dtype=np.int64)
        as_ = np.array(sorted({a for _, a in s}), dtype=np.int64)
        ann_introns_by_cs[k] = (ds, as_)
        pairs = sorted(s)
        ann_introns_pairs_by_cs[k] = (
            np.array([p[0] for p in pairs], dtype=np.int64),
            np.array([p[1] for p in pairs], dtype=np.int64),
        )

    bstats = bam_premrna_stats(BAM, ann_introns_by_cs)
    print(f"BAM stats (SRR15529844 K562 nano-COP): {bstats}", flush=True)

    tgenes = load_tusco_genes()
    ann_tusco = load_gtf_transcripts(TUSCO_DIR / 'annotation_tusco_regions_guided.gtf')
    tusco_ref = {tid: rec for tid, rec in ann_tusco.items() if rec['gid'] in tgenes}
    polya_sites = load_polya_sites(POLYA_BED)
    fa = pysam.FastaFile(str(GENOME))

    out = {'bam_stats': bstats, 'configs': {}}
    for cname, extra in CONFIGS:
        od = OUT_DIR / f'nanocop_{cname}'
        if od.exists():
            shutil.rmtree(od)
        t0 = time.perf_counter()
        cmd = [
            str(ISOBATH), 'assemble',
            '-b', str(BAM), '-r', str(GENOME), '-g', str(ANN_HUMAN),
            '-p', 'ont-drna', '-o', str(od), '-t', str(THREADS), '--force',
        ] + extra
        subprocess.run(cmd, capture_output=True, text=True, check=True)
        dt = round(time.perf_counter() - t0, 1)
        gtf = od / 'assembly.gtf'
        eps = round(float((od / 'assembly.noise.txt').read_text().splitlines()[0].split('\t')[1]), 4)
        mdf = pd.read_csv(od / 'assembly.mass.tsv', sep='\t')
        pre_reads = round(float(mdf['pre_mrna_assigned_reads'].sum()), 1) if 'pre_mrna_assigned_reads' in mdf.columns else 0.0
        tot_reads = round(float(mdf['total_modeled_reads'].sum()), 1) if 'total_modeled_reads' in mdf.columns else 0.0

        ortho = eval_nanocop_gtf(gtf, ann_ics, ann_introns_pairs_by_cs, polya_sites, fa)
        ev_all = evaluate_tusco(gtf, tusco_ref, subset='all')
        ev_me = evaluate_tusco(gtf, tusco_ref, subset='multi')
        row = {
            **ortho,
            'eps': eps,
            'tusco_all': round(ev_all['nrF1'], 2),
            'tusco_me': round(ev_me['nrF1'], 2),
            'pre_mrna_reads': pre_reads,
            'total_modeled_reads': tot_reads,
            's': dt,
        }
        out['configs'][cname] = row
        print(
            f"  [{cname:12s}] eps={eps:.4f} annME={ortho['ann_me']:5d} novME={ortho['nov_me']:4d} "
            f"(IR={ortho['nov_ir']:4d}) TUSCO={ev_all['nrF1']:.2f}%/{ev_me['nrF1']:.2f}% "
            f"pre={pre_reads:.0f}/{tot_reads:.0f} ({dt}s)",
            flush=True,
        )

    fa.close()
    (OUT_DIR / 'nanocop_premrna_results.json').write_text(json.dumps(out, indent=2))
    print('Done.', flush=True)


if __name__ == '__main__':
    main()
