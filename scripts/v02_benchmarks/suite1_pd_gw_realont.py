#!/usr/bin/env python3
"""Suite 1: Re-run on isobath v0.2.0 (v0.2.0):
  1. 12-cell Phase Diagram (Fig 7a-c)
  2. Genome-wide LRGASP PacBio 4 regimes, strict 2-fold OOCV (Fig 7d, Table 1)
  3. Realistic truncated ONT T1_realont chr1-8, strict 2-fold OOCV (Fig 7e, Table S1)
     + end-to-end assemble timing (Fig 10a)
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
ISOBATH = Path(os.environ.get('ISOBATH_BIN', 'isobath'))
PY = ROOT / 'env/mm/lr/bin/python'
GENOME = ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa'
OUT_DIR = Path(os.environ.get('OUT_DIR', str(ROOT / 'cache/v02_benchmarks')))
OUT_DIR.mkdir(parents=True, exist_ok=True)
TMP = Path('/tmp/v02_suite1')
if TMP.exists():
    shutil.rmtree(TMP)
TMP.mkdir(parents=True)
THREADS = 16

MODEL_EVEN = ROOT / 'cache/revision_r4/r4_1_dev/gbdt_multi_v2/model_even_cv.json'
MODEL_ODD = ROOT / 'cache/revision_r4/r4_1_dev/gbdt_multi_v2/model_odd_cv.json'
EVEN_CHROMS = {f'chr{i}' for i in range(2, 23, 2)}  # chr2,4,...,22


def run_cmd(cmd, timelog: Path | None = None):
    env = dict(os.environ, RAYON_NUM_THREADS=str(THREADS))
    t0 = time.perf_counter()
    if timelog is not None:
        full = ['/usr/bin/time', '-v', '-o', str(timelog)] + [str(c) for c in cmd]
    else:
        full = [str(c) for c in cmd]
    res = subprocess.run(full, capture_output=True, text=True, env=env)
    dt = round(time.perf_counter() - t0, 2)
    if res.returncode != 0:
        raise RuntimeError(f"Failed ({res.returncode}): {' '.join(map(str, cmd))}\n{res.stderr[-2000:]}")
    peak_mb = None
    if timelog is not None and timelog.exists():
        m = re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)', timelog.read_text())
        if m:
            peak_mb = round(int(m.group(1)) / 1024.0, 1)
    return dt, peak_mb


def eval_gtf(truth_gtf: Path, pred_gtf: Path, name: str, out_tsv: Path):
    cmd = [str(PY), str(ROOT / 'python/eval_gtf.py'), '--truth', str(truth_gtf), '--pred', f'{name}={pred_gtf}', '--out', str(out_tsv)]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    df = pd.read_csv(out_tsv, sep='\t')
    return {r['metric']: (float(r['precision']), float(r['recall']), float(r['f1'])) for _, r in df.iterrows()}


def stitch_oocv(even_gtf: Path, odd_gtf: Path, out_gtf: Path):
    """Strict 2-fold OOCV stitch: even chroms from model_even_cv (trained on odd),
    odd/other chroms from model_odd_cv (trained on even)."""
    with open(out_gtf, 'w') as fout:
        with open(even_gtf) as f:
            for line in f:
                if not line.startswith('#') and line.split('\t', 1)[0] in EVEN_CHROMS:
                    fout.write(line)
        with open(odd_gtf) as f:
            for line in f:
                if not line.startswith('#') and line.split('\t', 1)[0] not in EVEN_CHROMS:
                    fout.write(line)


def novel_ic_precision_recall(truth_gtf: Path, masked_gtf: Path, pred_gtf: Path):
    sys.path.insert(0, str(ROOT / 'python'))
    from quant_utils import chain_key, load_transcripts
    t_txs = load_transcripts(truth_gtf)
    m_txs = load_transcripts(masked_gtf)
    p_txs = load_transcripts(pred_gtf)
    t_ics = {chain_key(tx) for tx in t_txs.values() if chain_key(tx) is not None}
    m_ics = {chain_key(tx) for tx in m_txs.values() if chain_key(tx) is not None}
    p_ics = {chain_key(tx) for tx in p_txs.values() if chain_key(tx) is not None}
    wh = t_ics - m_ics
    nov = p_ics - m_ics
    tp = len(wh & nov)
    prec = tp / len(nov) if nov else 0.0
    rec = tp / len(wh) if wh else 0.0
    return prec, rec, tp, len(nov), len(wh)


def main():
    results = {'phase_diagram': [], 'lrgasp_pacbio': [], 't1_realont': []}

    # 1. 12-cell Phase Diagram (exact same BAMs/GTFs + adaptive Bayes flags as Fig 7a-c, using v0.2.0)
    print('=== 1. 12-CELL PHASE DIAGRAM ===', flush=True)
    pd_root = ROOT / 'cache/revision_r3/phase_diagram'
    pd_truth = pd_root / 'truth/truth_expressed_chr1-8.gtf'
    bams = {'T0': pd_root / 'reads/T0_native.bam', 'T1': pd_root / 'reads/T1_realont.bam', 'T2': pd_root / 'reads/T2_simont.bam'}
    t_names = {'T0': 'T0_native', 'T1': 'T1_realont', 'T2': 'T2_simont'}
    for T in ['T0', 'T1', 'T2']:
        for E in ['E0', 'E10', 'E25', 'E50']:
            cached_loci = ROOT / f'cache/revision_r4/ws3/pd/{t_names[T]}_{E}.loci.jsonl.gz'
            if cached_loci.exists():
                loci = cached_loci
            else:
                loci = TMP / f'pd_{T}_{E}.loci.jsonl.gz'
                gtf = pd_root / f'annotations/annot_{E}.gtf'
                run_cmd([
                    ISOBATH, 'build-loci', '--bam', bams[T], '--gtf', gtf, '--genome', GENOME,
                    '--out', loci, '--platform', 'pacbio', '--end-anchor', 'bayes',
                    '--threads', THREADS, '--force',
                ])
            pref = TMP / f'pd_{T}_{E}'
            dt, _ = run_cmd([
                ISOBATH, 'solve-loci', '--loci', loci, '--out', pref,
                '--platform', 'pacbio', '--end-anchor', 'bayes', '--bayes-target', 'adaptive',
                '--threads', THREADS, '--force',
            ])
            rep = Path(f'{pref}.lambda64.g0-rep.gtf')
            ev = eval_gtf(pd_truth, rep, f'{T}_{E}', TMP / f'pd_{T}_{E}.eval.tsv')
            row = {
                'cell': f'{T}_{E}', 'mode': 'bayes_adapt_obs',
                'full50_f1': round(ev['full'][2], 4), 'full50_p': round(ev['full'][0], 4),
                'full50_r': round(ev['full'][1], 4), 'ic_f1': round(ev['distinct_intron_chain'][2], 4),
                'solve_s': dt,
            }
            results['phase_diagram'].append(row)
            print(f"  PD {T}_{E} (obs): full50={row['full50_f1']:.4f} ic={row['ic_f1']:.4f} ({dt:.1f}s)", flush=True)

            if T in ('T1', 'T2'):
                pref_a = TMP / f'pd_{T}_{E}_ont'
                dt_a, _ = run_cmd([
                    ISOBATH, 'solve-loci', '--loci', loci, '--out', pref_a,
                    '--platform', 'ont', '--end-anchor', 'bayes', '--bayes-target', 'adaptive',
                    '--phase-junction-pairs', 'true', '--catalog-tier', 'off',
                    '--threads', THREADS, '--force',
                ])
                rep_a = Path(f'{pref_a}.lambda64.g0-rep.gtf')
                ev_a = eval_gtf(pd_truth, rep_a, f'{T}_{E}_ont', TMP / f'pd_{T}_{E}_ont.eval.tsv')
                row_a = {
                    'cell': f'{T}_{E}', 'mode': 'v02_ont_auto',
                    'full50_f1': round(ev_a['full'][2], 4), 'full50_p': round(ev_a['full'][0], 4),
                    'full50_r': round(ev_a['full'][1], 4), 'ic_f1': round(ev_a['distinct_intron_chain'][2], 4),
                    'solve_s': dt_a,
                }
                results['phase_diagram'].append(row_a)
                print(f"  PD {T}_{E} (v02_ont): full50={row_a['full50_f1']:.4f} ic={row_a['ic_f1']:.4f} ({dt_a:.1f}s)", flush=True)

    # 2. Genome-wide LRGASP PacBio (Table 1, strict 2-fold OOCV)
    print('\n=== 2. GENOME-WIDE LRGASP PACBIO (2-FOLD OOCV) ===', flush=True)
    pb_truth = ROOT / 'data/lrgasp/human_simulation/ground_truth/truth_expressed.gtf'
    pb_regimes = [
        ('pb_w00_j0',   ROOT / 'cache/revision_r4/ws1/pb_w00/loci.jsonl.gz', None),
        ('pb_w25_j0',   ROOT / 'cache/revision_r4/ws1/pb_w25/loci.jsonl.gz', ROOT / 'cache/revision_r3/withhold_25/annot_w25.gtf'),
        ('pb_w00_jemp', ROOT / 'cache/revision_r4/ws3/gw_jemp/pb_w00_jemp.loci.jsonl.gz', None),
        ('pb_w25_jemp', ROOT / 'cache/revision_r4/ws3/gw_jemp/pb_w25_jemp.loci.jsonl.gz', None),
    ]
    for name, loci, masked in pb_regimes:
        p_even = TMP / f'{name}_even'
        p_odd = TMP / f'{name}_odd'
        dt1, _ = run_cmd([
            ISOBATH, 'solve-loci', '--loci', loci, '--out', p_even,
            '--platform', 'pacbio', '--end-anchor', 'bayes', '--bayes-target', 'adaptive',
            '--candidates', 'observed-chain', '--phase-junction-pairs', 'true', '--catalog-tier', 'off',
            '--novel-prior', MODEL_EVEN, '--threads', THREADS, '--force',
        ])
        dt2, _ = run_cmd([
            ISOBATH, 'solve-loci', '--loci', loci, '--out', p_odd,
            '--platform', 'pacbio', '--end-anchor', 'bayes', '--bayes-target', 'adaptive',
            '--candidates', 'observed-chain', '--phase-junction-pairs', 'true', '--catalog-tier', 'off',
            '--novel-prior', MODEL_ODD, '--threads', THREADS, '--force',
        ])
        stitched = TMP / f'{name}_oocv.gtf'
        stitch_oocv(Path(f'{p_even}.lambda64.g0-rep.gtf'), Path(f'{p_odd}.lambda64.g0-rep.gtf'), stitched)
        ev = eval_gtf(pb_truth, stitched, name, TMP / f'{name}_oocv.eval.tsv')
        row = {
            'regime': name,
            'full50_f1': round(ev['full'][2], 4), 'full50_p': round(ev['full'][0], 4), 'full50_r': round(ev['full'][1], 4),
            'ic_f1': round(ev['distinct_intron_chain'][2], 4),
            'solve_s_avg': round(0.5 * (dt1 + dt2), 2),
        }
        if masked and masked.exists():
            np_, nr_, tp_, nn_, nwh_ = novel_ic_precision_recall(pb_truth, masked, stitched)
            row['novel_ic_p'] = round(np_, 4)
            row['novel_ic_r'] = round(nr_, 4)
        results['lrgasp_pacbio'].append(row)
        print(f"  {name:14s}: full50={row['full50_f1']:.4f} ic={row['ic_f1']:.4f} ({row['solve_s_avg']:.1f}s) {row.get('novel_ic_p','')}", flush=True)

    # 3. Realistic truncated ONT T1_realont chr1-8 (Table S1, Fig 7e, strict 2-fold OOCV)
    print('\n=== 3. REALISTIC TRUNCATED ONT T1_REALONT (2-FOLD OOCV + E2E TIMING) ===', flush=True)
    t1_loci = ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/marlin/t1.loci.jsonl.gz'
    t1_truth = ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/truth_chr1-8.gtf'
    t1_masked = ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/w25_jemp_chr1-8.gtf'
    for cand in ['auto', 'observed-chain']:
        p_even = TMP / f't1_{cand}_even'
        p_odd = TMP / f't1_{cand}_odd'
        dt1, _ = run_cmd([
            ISOBATH, 'solve-loci', '--loci', t1_loci, '--out', p_even,
            '--platform', 'ont', '--end-anchor', 'bayes', '--bayes-target', 'adaptive',
            '--candidates', cand, '--phase-junction-pairs', 'true', '--catalog-tier', 'off',
            '--novel-prior', MODEL_EVEN, '--threads', THREADS, '--force',
        ])
        dt2, _ = run_cmd([
            ISOBATH, 'solve-loci', '--loci', t1_loci, '--out', p_odd,
            '--platform', 'ont', '--end-anchor', 'bayes', '--bayes-target', 'adaptive',
            '--candidates', cand, '--phase-junction-pairs', 'true', '--catalog-tier', 'off',
            '--novel-prior', MODEL_ODD, '--threads', THREADS, '--force',
        ])
        stitched = TMP / f't1_{cand}_oocv.gtf'
        stitch_oocv(Path(f'{p_even}.lambda64.g0-rep.gtf'), Path(f'{p_odd}.lambda64.g0-rep.gtf'), stitched)
        ev = eval_gtf(t1_truth, stitched, f't1_{cand}', TMP / f't1_{cand}_oocv.eval.tsv')
        np_, nr_, tp_, nn_, nwh_ = novel_ic_precision_recall(t1_truth, t1_masked, stitched)
        row = {
            'mode': cand,
            'full50_f1': round(ev['full'][2], 4), 'full50_p': round(ev['full'][0], 4), 'full50_r': round(ev['full'][1], 4),
            'ic_f1': round(ev['distinct_intron_chain'][2], 4),
            'novel_ic_p': round(np_, 4), 'novel_ic_r': round(nr_, 4),
            'solve_s_avg': round(0.5 * (dt1 + dt2), 2),
        }
        results['t1_realont'].append(row)
        print(f"  T1_realont ({cand:14s}): full50={row['full50_f1']:.4f} (P={row['full50_p']:.4f} R={row['full50_r']:.4f}) ic={row['ic_f1']:.4f} novP={row['novel_ic_p']:.4f} novR={row['novel_ic_r']:.4f} solve={row['solve_s_avg']:.1f}s", flush=True)

    # End-to-end timing for T1_realont (build + solve, matching Fig 10a & Table S1)
    for cand in ['auto', 'observed-chain']:
        e2e_dir = TMP / f't1_e2e_{cand}'
        e2e_cmd = [
            ISOBATH, 'assemble',
            '--bam', ROOT / 'cache/revision_r3/phase_diagram/reads/T1_realont.bam',
            '--gtf', t1_masked, '--genome', GENOME,
            '--preset', 'ont', '--out-dir', e2e_dir,
            '--threads', THREADS, '--force', '--quiet',
        ]
        if cand == 'observed-chain':
            # Use build-loci + solve-loci? No, assemble doesn't expose --candidates; check build + solve sum
            pass
        else:
            dt_e2e, rss_mb = run_cmd(e2e_cmd, TMP / f't1_e2e_{cand}.time')
            results['t1_realont_e2e_auto'] = {'wall_s': dt_e2e, 'peak_rss_mb': rss_mb}
            print(f"  T1_realont E2E (isobath assemble --preset ont): {dt_e2e:.2f}s | {rss_mb:.1f} MB", flush=True)

    (OUT_DIR / 'suite1.json').write_text(json.dumps(results, indent=2))
    shutil.rmtree(TMP, ignore_errors=True)
    print('\n>>> SUITE 1 COMPLETE <<<', flush=True)


if __name__ == '__main__':
    main()
