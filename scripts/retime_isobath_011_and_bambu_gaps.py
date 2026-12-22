#!/usr/bin/env python3
"""1) Re-time isobath 0.1.1 (no double-pass BAM SHA-256, mimalloc + zlib-rs) at 16 threads on:
   - Realistic ONT (chr1-8, w25_jemp)
   - UHRR ONT R10.4.1 cDNA rep1
   - All 6 SG-NEx whole-library BAMs (1.5-27 GB, complete annotation)
   - All 3 real Mouse libraries (PacBio FLNC, ONT R10 cDNA, ONT RNA004 dRNA, 20%-withheld vM39)
2) Run Bambu 3.12.1 (16 cores) on:
   - Realistic ONT (chr1-8, w25_jemp) -> closes Bambu gap in Fig 7e & Table S1
   - UHRR TUSCO guided & TUSCO-novel (3 platforms on tusco_regions.bam) -> closes Bambu gap in Fig 8d-f & Table 2
"""
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path('/scratch1/txp-discovery-recomb2027')
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'python'))
from run_tusco_uhrr import load_tusco_genes, load_gtf_transcripts, evaluate_tusco, TUSCO_DIR

ISOBATH = Path('/scratch1/isobath/target/release/isobath')
BAMBU_RSCRIPT = ROOT / 'env/mm/bambu/bin/Rscript'
PY = ROOT / 'env/mm/lr/bin/python'
OUT = ROOT / 'cache/revision_r4/isobath_011_retime_and_bambu'
THREADS = 16


def timed_run(cmd, timelog: Path, stdout_log: Path, env=None):
    t0 = time.perf_counter()
    full = ['/usr/bin/time', '-v', '-o', str(timelog)] + [str(c) for c in cmd]
    with stdout_log.open('w') as f:
        subprocess.run(full, check=True, stdout=f, stderr=subprocess.STDOUT, env=env)
    wall = round(time.perf_counter() - t0, 2)
    peak_mb = None
    if timelog.exists():
        m = re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)', timelog.read_text())
        if m:
            peak_mb = round(int(m.group(1)) / 1024.0, 1)
    return wall, peak_mb


def run_isobath_timing():
    print('=' * 72)
    print('PART 1: RE-TIMING ISOBATH 0.1.1 (16 THREADS, NO DOUBLE-PASS BAM HASH)')
    print('=' * 72, flush=True)
    tdir = OUT / 'timing'
    tdir.mkdir(parents=True, exist_ok=True)
    jobs = [
        # Fig 10a
        ('real_ont_chr1_8',
         ROOT / 'cache/revision_r3/phase_diagram/reads/T1_realont.bam',
         ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/w25_jemp_chr1-8.gtf',
         ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa',
         'ont'),
        ('uhrr_r10_cdna_rep1',
         ROOT / 'data/modern_uhrr/ont_r10_cdna/uhrr_cdna_rep1.bam',
         ROOT / 'data/wtc11/annotation.gtf',
         ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa',
         'ont'),
        # Table 4 real mouse
        ('mouse_pb_flnc',
         ROOT / 'cache/revision_r4/cross_species/bams/mouse.pacbio_flnc.bam',
         ROOT / 'cache/revision_r4/cross_species/ref/mouse/held80.gtf',
         ROOT / 'cache/revision_r4/cross_species/ref/mouse/genome.fa',
         'pacbio'),
        ('mouse_ont_r10',
         ROOT / 'cache/revision_r4/cross_species/bams/mouse.cdna_r10.bam',
         ROOT / 'cache/revision_r4/cross_species/ref/mouse/held80.gtf',
         ROOT / 'cache/revision_r4/cross_species/ref/mouse/genome.fa',
         'ont'),
        ('mouse_ont_rna004',
         ROOT / 'cache/revision_r4/cross_species/bams/mouse.drna004.bam',
         ROOT / 'cache/revision_r4/cross_species/ref/mouse/held80.gtf',
         ROOT / 'cache/revision_r4/cross_species/ref/mouse/genome.fa',
         'ont-drna'),
        # SG-NEx 6 whole-library BAMs (Fig 9d & Table 3)
        ('sgnex_HEYA8_directRNA',
         ROOT / 'data/sgnex/bam/SGNex_HEYA8_directRNA_replicate1_run1.bam',
         ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs_corrected.gtf',
         ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs.fa',
         'ont-drna'),
        ('sgnex_HEYA8_PacBio',
         ROOT / 'data/sgnex/bam/SGNex_HEYA8_PacBio-SMRTcell_replicate4_run1.bam',
         ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs_corrected.gtf',
         ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs.fa',
         'pacbio'),
        ('sgnex_HEYA8_directcDNA',
         ROOT / 'data/sgnex/bam/SGNex_HEYA8_directcDNA_replicate1_run3.bam',
         ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs_corrected.gtf',
         ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs.fa',
         'ont'),
        ('sgnex_H9_directcDNA',
         ROOT / 'data/sgnex/bam/SGNex_H9_directcDNA_replicate2_run3.bam',
         ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs_corrected.gtf',
         ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs.fa',
         'ont'),
        ('sgnex_H9_cDNA',
         ROOT / 'data/sgnex/bam/SGNex_H9_cDNA_replicate2_run4.bam',
         ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs_corrected.gtf',
         ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs.fa',
         'ont'),
        ('sgnex_HEYA8_cDNA',
         ROOT / 'data/sgnex/bam/SGNex_HEYA8_cDNA_replicate1_run4.bam',
         ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs_corrected.gtf',
         ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs.fa',
         'ont'),
    ]

    results = {}
    for name, bam, gtf, genome, preset in jobs:
        odir = tdir / name
        odir.mkdir(parents=True, exist_ok=True)
        rec_file = odir / 'timing_result.json'
        if rec_file.exists():
            rec = json.loads(rec_file.read_text())
            results[name] = rec
            print(f'  [cached] {name:26s}: {rec["wall_s"]:7.2f} s | {rec["peak_rss_mb"]:7.1f} MB', flush=True)
            continue
        cmd = [
            ISOBATH, 'assemble',
            '--bam', bam,
            '--gtf', gtf,
            '--genome', genome,
            '--preset', preset,
            '--out-dir', odir / 'out',
            '--threads', str(THREADS),
            '--force', '--quiet',
        ]
        wall, peak_mb = timed_run(cmd, odir / 'time.log', odir / 'run.log')
        rec = {'name': name, 'preset': preset, 'wall_s': wall, 'peak_rss_mb': peak_mb}
        rec_file.write_text(json.dumps(rec, indent=2))
        results[name] = rec
        print(f'  [done]   {name:26s}: {wall:7.2f} s | {peak_mb:7.1f} MB', flush=True)

    sgnex_keys = [k for k in results if k.startswith('sgnex_')]
    tot_wall = sum(results[k]['wall_s'] for k in sgnex_keys)
    max_rss = max(results[k]['peak_rss_mb'] for k in sgnex_keys)
    print(f'\n>>> SG-NEx 6-BAM TOTAL (isobath 0.1.1): {tot_wall:.1f} s | max RSS {max_rss/1024:.2f} GB <<<', flush=True)
    (tdir / 'summary.json').write_text(json.dumps(results, indent=2))


def run_bambu_one(bam: Path, ann: Path, genome: Path, out_dir: Path, ncore: int = 16):
    expr_gtf = out_dir / 'bambu.expressed.gtf'
    if expr_gtf.exists() and expr_gtf.stat().st_size > 0:
        return expr_gtf
    out_dir.mkdir(parents=True, exist_ok=True)
    r_code = f'''
suppressMessages(library(bambu))
suppressMessages(library(Rsamtools))
cat("bambu", as.character(packageVersion("bambu")), "\\n")
ann <- prepareAnnotations("{ann}")
fa <- FaFile("{genome}")
se <- bambu(reads = "{bam}", annotations = ann, genome = fa, ncore = {ncore}, discovery = TRUE, quant = TRUE, verbose = FALSE)
writeBambuOutput(se, path = "{out_dir}")
'''
    r_script = out_dir / 'run_bambu.R'
    r_script.write_text(r_code)
    env = os.environ.copy()
    env['R_LIBS_USER'] = str(ROOT / 'env/renv')
    env['TMPDIR'] = str(ROOT / 'cache/tmp')
    Path(env['TMPDIR']).mkdir(parents=True, exist_ok=True)
    wall, peak_mb = timed_run([BAMBU_RSCRIPT, r_script], out_dir / 'time.log', out_dir / 'bambu.log', env=env)
    subprocess.run([str(PY), str(ROOT / 'python/bambu_filter.py'), str(out_dir)], check=True)
    (out_dir / 'timing.json').write_text(json.dumps({'wall_s': wall, 'peak_rss_mb': peak_mb}, indent=2))
    print(f'  [bambu] {out_dir.name:30s}: {wall:6.1f} s | {peak_mb:6.1f} MB', flush=True)
    return expr_gtf


def run_bambu_gaps():
    print('\n' + '=' * 72)
    print('PART 2: BAMBU 3.12.1 ON REALISTIC ONT (FIG 7e) & TUSCO (FIG 8d-f / TBL 2)')
    print('=' * 72, flush=True)
    bdir = OUT / 'bambu_gaps'
    bdir.mkdir(parents=True, exist_ok=True)
    genome = ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa'

    # 2a) Realistic ONT (chr1-8, w25_jemp)
    t1_dir = bdir / 'real_ont_chr1_8'
    t1_gtf = run_bambu_one(
        ROOT / 'cache/revision_r3/phase_diagram/reads/T1_realont.bam',
        ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/w25_jemp_chr1-8.gtf',
        genome,
        t1_dir,
        ncore=THREADS,
    )
    ev_out = t1_dir / 'bambu.eval.tsv'
    subprocess.run([
        str(PY), str(ROOT / 'python/eval_gtf.py'),
        '--truth', str(ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/truth_chr1-8.gtf'),
        '--annotation', str(ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/w25_jemp_chr1-8.gtf'),
        '--pred', f'bambu_3_12_1={t1_gtf}',
        '--out', str(ev_out),
    ], check=True)
    print('\n--- Bambu 3.12.1 on Realistic ONT (chr1-8, w25_jemp) ---')
    print(ev_out.read_text().strip(), flush=True)

    # 2b) TUSCO guided & TUSCO-novel on all 3 UHRR platforms (tusco_regions.bam)
    tgenes = load_tusco_genes()
    ann_tusco = load_gtf_transcripts(TUSCO_DIR / 'annotation_tusco_regions_guided.gtf')
    tusco_ref = {tid: rec for tid, rec in ann_tusco.items() if rec['gid'] in tgenes}

    tusco_summary = {}
    for plat in ['ont_r10', 'ont_rna004', 'pb_kinnex']:
        bam = TUSCO_DIR / f'{plat}.tusco_regions.bam'
        for mode, ann_name in [('guided', 'annotation_tusco_regions_guided.gtf'),
                               ('novel', 'annotation_tusco_regions_masked.gtf')]:
            odir = bdir / f'tusco_{mode}_{plat}'
            gtf = run_bambu_one(bam, TUSCO_DIR / ann_name, genome, odir, ncore=THREADS)
            res_all = evaluate_tusco(gtf, tusco_ref, 'all')
            res_me = evaluate_tusco(gtf, tusco_ref, 'multi')
            tusco_summary[f'{mode}_{plat}'] = {'all': res_all, 'multi': res_me}
            print(f'  TUSCO {mode:6s} {plat:10s} | All: Sn={res_all["Sn"]:5.2f} nrPre={res_all["nrPre"]:5.2f} nrF1={res_all["nrF1"]:5.2f} (TP={res_all["TP_genes"]}/46) | ME: Sn={res_me["Sn"]:5.2f} nrPre={res_me["nrPre"]:5.2f} nrF1={res_me["nrF1"]:5.2f} (TP={res_me["TP_genes"]}/23)', flush=True)

    (bdir / 'bambu_tusco_summary.json').write_text(json.dumps(tusco_summary, indent=2))


if __name__ == '__main__':
    run_isobath_timing()
    run_bambu_gaps()
