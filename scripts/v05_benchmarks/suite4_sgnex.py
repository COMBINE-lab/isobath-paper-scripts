#!/usr/bin/env python3
"""Suite 4: Re-run SG-NEx 6-library benchmark on isobath v0.2.0 (v0.2.0):
  1. Standalone spike-in (6 libs x complete + 3 withheld splits): Withheld F1/Rec, Complete F1, Conc rho/MARD/CV
  2. Standalone complete Oarfish 0.14.0 factorial (genome cov & trunc on v0.2.0 rep & fam catalogs)
  3. Whole-library (6 full BAMs, 1.5-27 GB, complete): E2E wall time & peak RSS, whole-lib spike-in F1/rho/MARD,
     and HEYA8 6-pair cross-protocol human multi-exon abundance concordance.
"""
import collections
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(os.environ.get('TXP_ROOT', '/scratch1/txp-discovery-recomb2027'))
sys.path.insert(0, str(ROOT / 'python'))
sys.path.insert(0, str(ROOT / 'scripts'))
from quant_utils import chain_key, load_method, load_transcripts, normalize
from transcript_matching import known_ids, load_transcripts as tm_load_transcripts, match_transcripts
from run_r4_1_sgnex_holdout import (
    ANN, GTF, HAS_SEQUIN, REF, SIRV_TRUTH, TRUTH,
    conc_metrics, load_truth_conc, spikein_class, spikein_subset,
)
from run_oarfish_014_factorial import ensure_collated_bam, load_oarfish_pooled, run_oarfish_genome

ISOBATH = Path(os.environ.get('ISOBATH_BIN', '/scratch1/isobath/target/release/isobath'))
OUT_DIR = Path(os.environ.get('OUT_DIR', str(ROOT / 'cache/v05_benchmarks')))
OUT_DIR.mkdir(parents=True, exist_ok=True)
TMP = ROOT / 'cache/v05_tmp/v05_suite4'
if TMP.exists():
    shutil.rmtree(TMP)
TMP.mkdir(parents=True)
THREADS = 16

LIBS = {
    'HEYA8_directRNA': ('SGNex_HEYA8_directRNA_replicate1_run1', 'ont-drna'),
    'HEYA8_PacBio': ('SGNex_HEYA8_PacBio-SMRTcell_replicate4_run1', 'pacbio'),
    'HEYA8_directcDNA': ('SGNex_HEYA8_directcDNA_replicate1_run3', 'ont'),
    'H9_directcDNA': ('SGNex_H9_directcDNA_replicate2_run3', 'ont'),
    'H9_cDNA': ('SGNex_H9_cDNA_replicate2_run4', 'ont'),
    'HEYA8_cDNA': ('SGNex_HEYA8_cDNA_replicate1_run4', 'ont'),
}

_TM_CACHE = {}
def cached_tm(p):
    s = str(p)
    if s not in _TM_CACHE:
        _TM_CACHE[s] = tm_load_transcripts(p)
    return _TM_CACHE[s]


def run_assemble(bam: Path, gtf: Path, preset: str, out_dir: Path, timelog: Path | None = None):
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(ISOBATH), 'assemble',
        '--bam', str(bam), '--gtf', str(gtf), '--genome', str(REF),
        '--preset', preset, '--out-dir', str(out_dir),
        '--threads', str(THREADS), '--force', '--quiet',
    ]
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
    return dt, peak_mb


def load_member_pooled(out_dir: Path, include_mono: bool = True):
    fam = load_transcripts(out_dir / 'assembly.all_members.gtf')
    ab = pd.read_csv(out_dir / 'assembly.abundance.tsv', sep='\t', keep_default_na=False)
    ab = ab[(ab['lambda'] == 64) & (ab['prior'] == 'g0') & ab['tier'].isin(['identified', 'representative', 'member'])].copy()
    ab['assigned_read_count'] = ab['assigned_read_count'].astype(float)
    val = ab.set_index('transcript_id')['assigned_read_count']
    pooled = collections.defaultdict(float)
    for tid, tx in fam.items():
        if tid not in val.index:
            continue
        ck = chain_key(tx, include_mono=include_mono)
        if ck is not None:
            pooled[ck] += float(val[tid])
    return dict(pooled)


def score_structure(out_dir: Path, lib: str, regime: str):
    pred_all = tm_load_transcripts(out_dir / 'assembly.gtf')
    if lib.startswith('HEYA8') and lib != 'HEYA8_PacBio':
        present = {'sirv', 'sequin'}
    elif lib == 'HEYA8_PacBio':
        present = {'sirv', 'sequin', 'ercc', 'longsirv'}
    else:
        present = {'sirv', 'ercc', 'longsirv'}
    pred = spikein_subset(pred_all, present)
    complete = cached_tm(GTF['complete'])
    truth = spikein_subset(complete, present)
    if regime == 'complete':
        tp = len(match_transcripts(pred, truth, end_tol=50))
        return {
            'lib': lib, 'regime': regime, 'n_pred': len(pred), 'n_truth': len(truth), 'tp': tp,
            'precision': tp / len(pred) if pred else float('nan'),
            'recall': tp / len(truth) if truth else float('nan'),
            'f1': 2 * tp / (len(pred) + len(truth)) if (pred or truth) else float('nan'),
        }
    else:
        seed = int(regime.split('_')[1])
        withheld_ids = {l.strip() for l in open(ANN / f'withheld_{seed}.withheld_ids.txt') if l.strip()}
        ann_spike = spikein_subset(cached_tm(ANN / f'withheld_{seed}.gtf'), present)
        withheld_truth = {t: v for t, v in truth.items() if t in withheld_ids}
        known = known_ids(pred, ann_spike, end_tol=50)
        novel_pred = {t: v for t, v in pred.items() if t not in known}
        tp = len(match_transcripts(novel_pred, withheld_truth, end_tol=50))
        return {
            'lib': lib, 'regime': regime, 'n_pred': len(pred), 'n_novel_pred': len(novel_pred),
            'n_withheld': len(withheld_truth), 'tp': tp,
            'precision': tp / len(novel_pred) if novel_pred else float('nan'),
            'recall': tp / len(withheld_truth) if withheld_truth else float('nan'),
            'f1': 2 * tp / (len(novel_pred) + len(withheld_truth)) if (novel_pred or withheld_truth) else float('nan'),
        }


def score_conc_pooled(pooled: dict, lib: str, label: str):
    rows = []
    fname, col = SIRV_TRUTH[lib]
    equimolar = 'e0' in fname
    sirv_truth = cached_tm(TRUTH / 'sirv_structure.gtf')
    sirv_conc = load_truth_conc(fname, col)
    sirv_mult = collections.Counter(chain_key(t, include_mono=True) for t in sirv_truth.values())
    comp = cached_tm(GTF['complete'])
    seq = {t: v for t, v in comp.items() if v.chrom == 'chrIS'}
    sconc = load_truth_conc('sequin_mixA_v2.tsv', 'mixA_v2_conc')
    seq_mult = collections.Counter(chain_key(t, include_mono=True) for t in seq.values())

    spike = {k: v for k, v in pooled.items()
             if spikein_class(k[0], k[2][1] if k[2][0] == 'mono' else k[2][0][0]) is not None}
    cpm = normalize(spike)
    est, tru = [], []
    for tid, t in sirv_truth.items():
        ck = chain_key(t, include_mono=True)
        est.append(cpm.get(ck, 0.0) / sirv_mult[ck])
        tru.append(sirv_conc[tid][1])
    m = conc_metrics(est, tru, equimolar=equimolar)
    rows.append(dict(target='SIRV_' + ('E0' if equimolar else 'E2'), lib=lib, method=label, **m))
    if lib in HAS_SEQUIN:
        est2, tru2 = [], []
        for tid, t in seq.items():
            if sconc.get(tid, (None, None))[1] is None:
                continue
            ck = chain_key(t, include_mono=True)
            est2.append(cpm.get(ck, 0.0) / seq_mult[ck])
            tru2.append(sconc[tid][1])
        m2 = conc_metrics(est2, tru2, equimolar=False)
        rows.append(dict(target='sequin_MixA_v2', lib=lib, method=label, **m2))
    return rows


def main():
    results = {
        'standalone_complete': [], 'standalone_withheld': [], 'standalone_conc': [], 'standalone_oarfish': [],
        'whole_lib_timing': [], 'whole_lib_complete': [], 'whole_lib_conc': [], 'heya8_concordance': [],
    }

    print('=== 1. SG-NEX STANDALONE SPIKE-IN (6 LIBS x 4 REGIMES + OARFISH 0.14.0) ===', flush=True)
    for lib, (ds, preset) in LIBS.items():
        sbam = ROOT / f'cache/revision_r2/sgnex_assay/standalone_bam/{ds}.spikein.bam'
        for regime in ['complete', 'withheld_1729', 'withheld_2718', 'withheld_31415']:
            odir = TMP / 'standalone' / regime / lib
            run_assemble(sbam, GTF[regime], preset, odir)
            st = score_structure(odir, lib, regime)
            if regime == 'complete':
                results['standalone_complete'].append(st)
                entry_rep = {'name': 'v02_rep', 'format': 'marlin_counts', 'gtf': str(odir / 'assembly.gtf'),
                             'counts': str(odir / 'assembly.counts.tsv'), 'missing_quant_ids_as_zero': {}}
                rep_pooled = load_method(entry_rep, include_mono=True, quantity='native')[0]
                mem_pooled = load_member_pooled(odir, include_mono=True)
                results['standalone_conc'].extend(score_conc_pooled(rep_pooled, lib, 'v02_rep_native'))
                results['standalone_conc'].extend(score_conc_pooled(mem_pooled, lib, 'v02_mem_native'))
                # Oarfish 0.14.0 on v0.2.0 standalone complete catalogs
                collated = ensure_collated_bam(
                    sbam, TMP / f'coll_{lib}.bam',
                    prev_bam=ROOT / f'cache/revision_r4/oarfish_0_14_factorial/sgnex/{lib}/reads.collated.bam',
                )
                sf = 'fw' if preset == 'ont-drna' else None
                for cat_tag, gtf_p in [('v02_mem', odir / 'assembly.all_members.gtf'), ('v02_rep', odir / 'assembly.gtf')]:
                    for cov_mode, mlab in [('logistic', 'of_cov'), ('truncation', 'of_trunc')]:
                        qf = run_oarfish_genome(collated, gtf_p, REF, TMP / f'of_{lib}_{cat_tag}_{mlab}', strand_filter=sf, cov_mode=cov_mode)
                        of_pooled, _, _ = load_oarfish_pooled(gtf_p, qf, include_mono=True)
                        results['standalone_oarfish'].extend(score_conc_pooled(of_pooled, lib, f'{cat_tag}_{mlab}'))
            else:
                results['standalone_withheld'].append(st)
        wh_f1s = [r['f1'] for r in results['standalone_withheld'] if r['lib'] == lib]
        wh_recs = [r['recall'] for r in results['standalone_withheld'] if r['lib'] == lib]
        cf1 = [r['f1'] for r in results['standalone_complete'] if r['lib'] == lib][0]
        print(f"  [standalone] {lib:18s} compF50={cf1:.4f} whF50={np.mean(wh_f1s):.4f} whRec={np.mean(wh_recs):.4f}", flush=True)

    print('\n=== 2. SG-NEX WHOLE-LIBRARY (6 FULL BAMS, 16 THREADS E2E TIMING + ACCURACY + HEYA8 CONCORDANCE) ===', flush=True)
    heya8_vecs_rep = {}
    heya8_vecs_mem = {}
    for lib, (ds, preset) in LIBS.items():
        wbam = ROOT / f'data/sgnex/bam/{ds}.bam'
        odir = TMP / 'whole_library' / lib
        tlog = TMP / f'wl_{lib}.time'
        dt, rss_mb = run_assemble(wbam, GTF['complete'], preset, odir, timelog=tlog)
        results['whole_lib_timing'].append({'lib': lib, 'preset': preset, 'wall_s': dt, 'peak_rss_mb': rss_mb})
        st = score_structure(odir, lib, 'complete')
        results['whole_lib_complete'].append(st)
        entry_rep = {'name': 'v02_rep', 'format': 'marlin_counts', 'gtf': str(odir / 'assembly.gtf'),
                     'counts': str(odir / 'assembly.counts.tsv'), 'missing_quant_ids_as_zero': {}}
        rep_pooled = load_method(entry_rep, include_mono=True, quantity='native')[0]
        mem_pooled = load_member_pooled(odir, include_mono=True)
        results['whole_lib_conc'].extend(score_conc_pooled(rep_pooled, lib, 'v02_rep_wl'))
        results['whole_lib_conc'].extend(score_conc_pooled(mem_pooled, lib, 'v02_mem_wl'))
        if lib.startswith('HEYA8'):
            heya8_vecs_rep[lib] = normalize({k: v for k, v in rep_pooled.items() if k[0] not in ('chrIS', 'SIRVomeERCCome') and k[2][0] != 'mono' and v > 0})
            heya8_vecs_mem[lib] = normalize({k: v for k, v in mem_pooled.items() if k[0] not in ('chrIS', 'SIRVomeERCCome') and k[2][0] != 'mono' and v > 0})
        print(f"  [whole-lib]  {lib:18s} {dt:7.2f}s | {rss_mb:7.1f} MB | spikeF50={st['f1']:.4f}", flush=True)
        # Clean up large whole-lib GTFs immediately after scoring to keep /tmp small
        shutil.rmtree(odir, ignore_errors=True)

    # HEYA8 6-pair cross-protocol concordance
    heya8_libs = ['HEYA8_cDNA', 'HEYA8_directcDNA', 'HEYA8_directRNA', 'HEYA8_PacBio']
    for view_name, vecs in [('v02_rep', heya8_vecs_rep), ('v02_mem', heya8_vecs_mem)]:
        for i in range(len(heya8_libs)):
            for j in range(i + 1, len(heya8_libs)):
                a, b = heya8_libs[i], heya8_libs[j]
                va, vb = vecs[a], vecs[b]
                common = sorted(set(va) & set(vb))
                xa = np.array([va[k] for k in common], float)
                xb = np.array([vb[k] for k in common], float)
                xa *= 1e6 / xa.sum()
                xb *= 1e6 / xb.sum()
                mard = float(np.mean(np.abs(xa - xb) / (xa + xb)))
                rho = float(spearmanr(xa, xb).statistic)
                results['heya8_concordance'].append({
                    'view': view_name, 'pair': f'{a}_vs_{b}', 'n_common': len(common),
                    'jaccard': round(len(common) / len(set(va) | set(vb)), 4),
                    'common_mard': round(mard, 4), 'common_spearman': round(rho, 4),
                })

    tot_wall = sum(r['wall_s'] for r in results['whole_lib_timing'])
    max_rss = max(r['peak_rss_mb'] for r in results['whole_lib_timing'])
    print(f"\n>>> SG-NEx 6-BAM TOTAL (v0.2.0): {tot_wall:.1f}s | max RSS {max_rss/1024:.2f} GB <<<", flush=True)
    print(f"  Standalone Withheld F1={np.mean([r['f1'] for r in results['standalone_withheld']]):.4f} Rec={np.mean([r['recall'] for r in results['standalone_withheld']]):.4f}", flush=True)
    print(f"  Standalone Complete F1={np.mean([r['f1'] for r in results['standalone_complete']]):.4f} | Whole-lib Complete F1={np.mean([r['f1'] for r in results['whole_lib_complete']]):.4f}", flush=True)

    (OUT_DIR / 'suite4.json').write_text(json.dumps(results, indent=2, default=str))
    shutil.rmtree(TMP, ignore_errors=True)
    print('\n>>> SUITE 4 COMPLETE <<<', flush=True)


if __name__ == '__main__':
    main()
