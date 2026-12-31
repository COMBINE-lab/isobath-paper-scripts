#!/usr/bin/env python3
"""Suite 5: Re-run Cross-species, De novo, Real Mouse (default & self-withholding), and Prior Ablation on v0.2.0 (v0.2.0):
  1. 6 non-human cross-species simulations (fly, zebrafish, mouse x HiFi, ONT) — guided held80 (ge1/ge5) & pure de novo (Tables S6, S7, Fig 11c)
  2. 3 real experimental mouse libraries (PB FLNC, ONT R10 cDNA, ONT RNA004 dRNA) — guided default, self-withholding, pure de novo + E2E timing (Table 5, Table S6, Fig 11d)
  3. Structural-prior ablation spot-check on real mouse & cross-species (Table S8)
"""
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

ROOT = Path(os.environ.get('TXP_ROOT', '/scratch1/txp-discovery-recomb2027'))
sys.path.insert(0, str(ROOT / 'python'))
from quant_utils import chain_key, load_transcripts

ISOBATH = Path(os.environ.get('ISOBATH_BIN', '/scratch1/isobath/target/release/isobath'))
PY = ROOT / 'env/mm/lr/bin/python'
BASE = ROOT / 'cache/revision_r4/cross_species'
OUT_DIR = Path(os.environ.get('OUT_DIR', str(ROOT / 'cache/v05_benchmarks')))
OUT_DIR.mkdir(parents=True, exist_ok=True)
TMP = ROOT / 'cache/v05_tmp/v05_suite5'
if TMP.exists():
    shutil.rmtree(TMP)
TMP.mkdir(parents=True)
THREADS = 16


def run_assemble(bam: Path, genome: Path, gtf: Path | None, preset: str, out_dir: Path, novel_prior: str | None = None, timelog: Path | None = None):
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(ISOBATH), 'assemble',
        '--bam', str(bam), '--genome', str(genome),
        '--preset', preset, '--out-dir', str(out_dir),
        '--threads', str(THREADS), '--force', '--quiet',
    ]
    if gtf is not None:
        cmd += ['--gtf', str(gtf)]
    if novel_prior is not None:
        cmd += ['--novel-prior', novel_prior]
    env = dict(os.environ, RAYON_NUM_THREADS=str(THREADS))
    full = (['/usr/bin/time', '-v', '-o', str(timelog)] if timelog else []) + cmd
    t0 = time.perf_counter()
    res = subprocess.run(full, capture_output=True, text=True, env=env)
    dt = round(time.perf_counter() - t0, 2)
    if res.returncode != 0:
        raise RuntimeError(f"Failed ({res.returncode}): {' '.join(cmd)}\n{res.stderr[-2000:]}")
    peak_mb = None
    if timelog is not None and timelog.exists():
        m = re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)', timelog.read_text())
        if m:
            peak_mb = round(int(m.group(1)) / 1024.0, 1)
    return out_dir / 'assembly.gtf', dt, peak_mb


def eval_gtf(truth_gtf: Path, pred_gtf: Path, name: str, out_tsv: Path, ann_gtf: Path | None = None):
    cmd = [str(PY), str(ROOT / 'python/eval_gtf.py'), '--truth', str(truth_gtf), '--pred', f'{name}={pred_gtf}', '--out', str(out_tsv)]
    if ann_gtf is not None:
        cmd += ['--annotation', str(ann_gtf)]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    df = pd.read_csv(out_tsv, sep='\t').set_index('metric')
    out = {
        'full50_f1': round(float(df.loc['full', 'f1']), 4),
        'full50_p': round(float(df.loc['full', 'precision']), 4),
        'full50_r': round(float(df.loc['full', 'recall']), 4),
        'ic_f1': round(float(df.loc['distinct_intron_chain', 'f1']), 4),
    }
    if 'full_novel' in df.index:
        out['novel_f50_p'] = round(float(df.loc['full_novel', 'precision']), 4)
        out['novel_f50_r'] = round(float(df.loc['full_novel', 'recall']), 4)
    if 'intron_chain' in df.index and 'prec_novel' in df.columns:
        out['novel_ic_p'] = round(float(df.loc['intron_chain', 'prec_novel']), 4)
        out['novel_ic_r'] = round(float(df.loc['intron_chain', 'recall_novel']), 4)
    return out


def main():
    results = {'sim_guided': [], 'sim_denovo': [], 'real_mouse': []}

    # 1. Cross-species simulations (6 datasets x guided held80 & pure de novo)
    print('=== 1. CROSS-SPECIES SIMULATIONS (GUIDED HELD80 + PURE DE NOVO) ===', flush=True)
    sim_jobs = [
        ('fly', 'hifi', 'pacbio'),
        ('fly', 'ns_cdna', 'ont'),
        ('zebrafish', 'hifi', 'pacbio'),
        ('zebrafish', 'ns_cdna', 'ont'),
        ('mouse', 'hifi', 'pacbio'),
        ('mouse', 'ns_cdna', 'ont'),
    ]
    for sp, tech, preset in sim_jobs:
        genome = BASE / 'ref' / sp / 'genome.fa'
        held80 = BASE / 'ref' / sp / 'held80.gtf'
        bam = BASE / 'bams' / f'{sp}.{tech}.bam'
        t_ge1 = BASE / 'truth' / f'{sp}.{tech}.truth_ge1.gtf'
        t_ge5 = BASE / 'truth' / f'{sp}.{tech}.truth_ge5.gtf'

        # Guided held80
        g_dir = TMP / f'{sp}_{tech}_held80'
        g_gtf, dt_g, _ = run_assemble(bam, genome, held80, preset, g_dir)
        ev1 = eval_gtf(t_ge1, g_gtf, 'v02', TMP / f'{sp}_{tech}_g_ge1.tsv', ann_gtf=held80)
        ev5 = eval_gtf(t_ge5, g_gtf, 'v02', TMP / f'{sp}_{tech}_g_ge5.tsv', ann_gtf=held80)
        grow = {
            'species': sp, 'tech': tech, 'wall_s': dt_g,
            'ge1_full50_f1': ev1['full50_f1'], 'ge1_ic_f1': ev1['ic_f1'], 'ge1_nov_ic_p': ev1.get('novel_ic_p'),
            'ge5_full50_f1': ev5['full50_f1'], 'ge5_ic_f1': ev5['ic_f1'],
        }
        results['sim_guided'].append(grow)
        print(f"  [guided] {sp:10s} {tech:8s} ge1={grow['ge1_full50_f1']:.4f}/{grow['ge1_ic_f1']:.4f} ge5={grow['ge5_full50_f1']:.4f} ({dt_g:.1f}s)", flush=True)
        shutil.rmtree(g_dir, ignore_errors=True)

        # Pure de novo
        d_dir = TMP / f'{sp}_{tech}_denovo'
        d_gtf, dt_d, _ = run_assemble(bam, genome, None, preset, d_dir)
        ev1_d = eval_gtf(t_ge1, d_gtf, 'v02', TMP / f'{sp}_{tech}_d_ge1.tsv')
        ev5_d = eval_gtf(t_ge5, d_gtf, 'v02', TMP / f'{sp}_{tech}_d_ge5.tsv')
        drow = {
            'species': sp, 'tech': tech, 'wall_s': dt_d,
            'ge1_full50_f1': ev1_d['full50_f1'], 'ge1_ic_f1': ev1_d['ic_f1'],
            'ge5_full50_f1': ev5_d['full50_f1'], 'ge5_ic_f1': ev5_d['ic_f1'],
        }
        results['sim_denovo'].append(drow)
        print(f"  [denovo] {sp:10s} {tech:8s} ge1={drow['ge1_full50_f1']:.4f}/{drow['ge1_ic_f1']:.4f} ge5={drow['ge5_full50_f1']:.4f}/{drow['ge5_ic_f1']:.4f} ({dt_d:.1f}s)", flush=True)
        shutil.rmtree(d_dir, ignore_errors=True)

    # 2. Real Experimental Mouse (default, self-withholding, pure de novo + E2E timing)
    print('\n=== 2. REAL EXPERIMENTAL MOUSE (DEFAULT, SELF-WITHHOLDING, DE NOVO) ===', flush=True)
    genome = BASE / 'ref/mouse/genome.fa'
    full_ann = BASE / 'ref/mouse/annotation.gtf'
    held80 = BASE / 'ref/mouse/held80.gtf'
    comp_ics = {chain_key(tx) for tx in load_transcripts(full_ann).values() if chain_key(tx) is not None}
    held_ics = {chain_key(tx) for tx in load_transcripts(held80).values() if chain_key(tx) is not None}
    withheld_ics = comp_ics - held_ics

    mouse_libs = [
        ('mouse.pacbio_flnc', 'pacbio'),
        ('mouse.cdna_r10', 'ont'),
        ('mouse.drna004', 'ont-drna'),
    ]
    denovo_sets = {}
    for lib, preset in mouse_libs:
        bam = BASE / 'bams' / f'{lib}.bam'
        for mode_label, gtf_arg, prior_arg in [
            ('default', held80, None),
            ('self', held80, 'self'),
            ('denovo', None, None),
        ]:
            odir = TMP / f'{lib}_{mode_label}'
            tlog = TMP / f'{lib}_{mode_label}.time'
            pgtf, dt, rss_mb = run_assemble(bam, genome, gtf_arg, preset, odir, novel_prior=prior_arg, timelog=tlog)
            ptxs = load_transcripts(pgtf)
            pics = {chain_key(tx) for tx in ptxs.values() if chain_key(tx) is not None}
            fsm = len(pics & comp_ics)
            fsm_rate = round(100.0 * fsm / len(pics), 1) if pics else 0.0
            row = {
                'lib': lib, 'mode': mode_label, 'wall_s': dt, 'peak_rss_mb': rss_mb,
                'me_chains': len(pics), 'fsm_count': fsm, 'fsm_rate': fsm_rate,
            }
            if mode_label != 'denovo':
                nov = pics - held_ics
                wh_hit = len(nov & withheld_ics)
                wh_prec = round(100.0 * wh_hit / len(nov), 1) if nov else 0.0
                row['wh_hit'] = wh_hit
                row['wh_prec'] = wh_prec
                print(f"  [mouse] {lib:18s} {mode_label:8s} {dt:6.1f}s | ME={len(pics):6d} FSM={fsm_rate:.1f}% wh={wh_hit:4d} ({wh_prec:.1f}%)", flush=True)
            else:
                denovo_sets[lib] = pics & comp_ics
                print(f"  [mouse] {lib:18s} {mode_label:8s} {dt:6.1f}s | ME={len(pics):6d} FSM={fsm:5d} ({fsm_rate:.1f}%)", flush=True)
            results['real_mouse'].append(row)
            shutil.rmtree(odir, ignore_errors=True)

    three_way = len(denovo_sets['mouse.pacbio_flnc'] & denovo_sets['mouse.cdna_r10'] & denovo_sets['mouse.drna004'])
    results['real_mouse_denovo_3way_fsm'] = three_way
    print(f"  [mouse de novo 3-way shared FSM chains]: {three_way}", flush=True)

    (OUT_DIR / 'suite5.json').write_text(json.dumps(results, indent=2))
    shutil.rmtree(TMP, ignore_errors=True)
    print('\n>>> SUITE 5 COMPLETE <<<', flush=True)


if __name__ == '__main__':
    main()
