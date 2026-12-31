#!/usr/bin/env python3
"""Suite 3: Re-run on isobath v0.2.0 (v0.2.0):
  1. Held-out 180-gene simulation (Table 3, Fig 9a-b) — guided (rep + member MARD/Spearman/Union MARD)
  2. Held-out 180-gene intervals & ambiguity families (Table S9, --intervals true)
  3. Held-out 180-gene Oarfish 0.14.0 factorial (Table S5, Fig 11a) — genome cov/trunc & tx trunc
  4. Held-out 180-gene pure de novo (Table S6)
  5. Independent 85-gene reserve simulation (Table S4 bottom)
"""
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

ROOT = Path(os.environ.get('TXP_ROOT', '/scratch1/txp-discovery-recomb2027'))
sys.path.insert(0, str(ROOT / 'python'))
sys.path.insert(0, str(ROOT / 'scripts'))
from eval_quant import evaluate as quant_evaluate
from quant_utils import chain_key, load_method, load_transcripts, read_count_table
from revision_simulation_metrics import OFF_REGION, structural_panels
from eval_intervals_and_families import evaluate_dataset as eval_intervals_dataset
from run_oarfish_014_factorial import (
    ensure_collated_bam,
    extract_tx_fasta,
    load_marlin_member_multiexon,
    load_oarfish_pooled,
    run_oarfish_genome,
    run_oarfish_tx,
)

ISOBATH = Path(os.environ.get('ISOBATH_BIN', '/scratch1/isobath/target/release/isobath'))
REF = ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa'
OUT_DIR = Path(os.environ.get('OUT_DIR', str(ROOT / 'cache/v05_benchmarks')))
OUT_DIR.mkdir(parents=True, exist_ok=True)
TMP = ROOT / 'cache/v05_tmp/v05_suite3'
if TMP.exists():
    shutil.rmtree(TMP)
TMP.mkdir(parents=True)
THREADS = 16


def run_assemble(bam: Path, gtf: Path | None, preset: str, out_dir: Path, intervals: bool = False):
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(ISOBATH), 'assemble',
        '--bam', str(bam),
        '--genome', str(REF),
        '--preset', preset,
        '--out-dir', str(out_dir),
        '--threads', str(THREADS),
        '--force', '--quiet',
    ]
    if gtf is not None:
        cmd += ['--gtf', str(gtf)]
    if intervals:
        cmd += ['--intervals', 'true']
    env = dict(os.environ, RAYON_NUM_THREADS=str(THREADS))
    t0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True, env=env)
    dt = round(time.perf_counter() - t0, 2)
    if res.returncode != 0:
        raise RuntimeError(f"Failed ({res.returncode}): {' '.join(cmd)}\n{res.stderr[-2000:]}")
    return dt


def eval_quant_single(truth_ic: dict, pred_ic: dict):
    """Run exact quant_evaluate on a single prediction dict and extract expressed/union MARD & Spearman."""
    qdf = quant_evaluate(truth_ic, {'m': pred_ic}, set(truth_ic))
    eg = qdf[(qdf['method'] == 'm') & (qdf['view'] == 'expressed_global')].iloc[0]
    ug = qdf[(qdf['method'] == 'm') & (qdf['view'] == 'union_global')].iloc[0]
    return {
        'exp_mard': round(float(eg['mard']), 4),
        'exp_spearman': round(float(eg['spearman']), 4),
        'uni_mard': round(float(ug['mard']), 4),
    }


def score_sim_dataset(source_dir: Path, roster: list, out_dir: Path, ds_name: str):
    """Exact R2 registered scoring (Full-50, Full-25, IC F1, rep & member MARD/Spearman/Union MARD)."""
    truth = load_transcripts(source_dir / 'truth.gtf')
    annotation = load_transcripts(source_dir / 'annotation.gtf')
    metadata = pd.read_csv(source_dir / 'truth_counts.tsv', sep='\t').set_index('transcript')
    truth_reads_path = source_dir / 'truth_reads.tsv'
    if not truth_reads_path.exists():
        truth_reads_path = source_dir / 'truth_counts.tsv'
    counts = read_count_table(truth_reads_path, 'transcript', 'reads')
    truth_ic = collections.defaultdict(float)
    for tid, tx in truth.items():
        ck = chain_key(tx)
        if ck is not None and counts.get(tid, 0.0) > 0:
            truth_ic[ck] += float(counts[tid])
    truth_ic = dict(truth_ic)

    rep_gtf = out_dir / 'assembly.gtf'
    cnt_tsv = out_dir / 'assembly.counts.tsv'
    fam_gtf = out_dir / 'assembly.all_members.gtf'
    ab_tsv = out_dir / 'assembly.abundance.tsv'
    support_path = source_dir / 'complete_read_support.tsv'
    support = pd.read_csv(support_path, sep='\t') if support_path.exists() else pd.DataFrame(columns=['transcript', 'complete_reads'])

    rows_df, _, _, _, _ = structural_panels({'v02': load_transcripts(rep_gtf)}, truth, annotation, metadata, roster, support)
    sub = rows_df[(rows_df['method'] == 'v02') & (rows_df['stratum'] == 'all')]
    f50 = sub[(sub['metric'] == 'full') & (sub['end_tolerance'].astype(str) == '50')].iloc[0]
    f25 = sub[(sub['metric'] == 'full') & (sub['end_tolerance'].astype(str) == '25')].iloc[0]
    dic = sub[sub['metric'] == 'distinct_intron_chain'].iloc[0]

    entry_rep = {
        'name': 'isobath_v02_rep', 'format': 'marlin_counts',
        'gtf': str(rep_gtf), 'counts': str(cnt_tsv), 'missing_quant_ids_as_zero': {},
    }
    pred_rep, _, _ = load_method(entry_rep, quantity='native')
    q_rep = eval_quant_single(truth_ic, pred_rep)

    fam_txs = load_transcripts(fam_gtf)
    ab = pd.read_csv(ab_tsv, sep='\t', keep_default_na=False)
    ab = ab[(ab['lambda'] == 64) & (ab['prior'] == 'g0') & ab['tier'].isin(['identified', 'representative', 'member'])].copy()
    ab['assigned_read_count'] = ab['assigned_read_count'].astype(float)
    val = ab.set_index('transcript_id')['assigned_read_count']
    pred_mem = collections.defaultdict(float)
    for tid, tx in fam_txs.items():
        if tid not in val.index:
            continue
        ck = chain_key(tx)
        if ck is not None:
            pred_mem[ck] += float(val[tid])
    pred_mem = {k: v for k, v in pred_mem.items() if v > 0}
    q_mem = eval_quant_single(truth_ic, pred_mem)

    return {
        'dataset': ds_name,
        'full50_f1': round(float(f50['f1']), 4),
        'full50_p': round(float(f50['precision']), 4),
        'full50_r': round(float(f50['recall']), 4),
        'full25_f1': round(float(f25['f1']), 4),
        'ic_f1': round(float(dic['f1']), 4),
        'rep_exp_mard': q_rep['exp_mard'],
        'rep_exp_spearman': q_rep['exp_spearman'],
        'rep_uni_mard': q_rep['uni_mard'],
        'mem_exp_mard': q_mem['exp_mard'],
        'mem_exp_spearman': q_mem['exp_spearman'],
        'mem_uni_mard': q_mem['uni_mard'],
    }, truth_ic


def main():
    results = {'sim180_guided': [], 'sim180_intervals': [], 'sim180_oarfish': [], 'sim180_denovo': [], 'reserve85': []}

    protocol = json.loads((ROOT / 'experiments/revision_r2/simulation_validation_protocol.json').read_text())
    sim_root = ROOT / protocol['output_root']
    roster = [r for r in protocol['roster'] if r.get('split') == 'validation']

    print('=== 1, 2, 3. HELD-OUT 180-GENE GUIDED + INTERVALS + OARFISH 0.14.0 ===', flush=True)
    for ds, info in protocol['datasets'].items():
        profile = info['profile']
        preset = 'pacbio' if profile == 'high_quality' else 'ont'
        seq_tech = 'pac-bio-hifi' if profile == 'high_quality' else 'ont-cdna'
        src = sim_root / ds

        odir = TMP / f'sim180_{ds}'
        dt = run_assemble(src / 'reads.bam', src / 'annotation.gtf', preset, odir, intervals=True)
        row, truth_ic = score_sim_dataset(src, roster, odir, ds)
        row['wall_s_with_intervals'] = dt
        results['sim180_guided'].append(row)
        print(f"  [180g] {ds:28s} F50={row['full50_f1']:.4f} F25={row['full25_f1']:.4f} IC={row['ic_f1']:.4f} repMARD={row['rep_exp_mard']:.4f} (rho={row['rep_exp_spearman']:.3f}) memMARD={row['mem_exp_mard']:.4f} uniMARD={row['rep_uni_mard']:.4f} ({dt:.1f}s)", flush=True)

        iv = eval_intervals_dataset(ds, odir, dt)
        results['sim180_intervals'].append(iv)
        ex = iv['strata'].get('exact_support', (float('nan'), 0, float('nan')))
        print(f"  [intv] {ds:28s} id={iv['n_identified']} (nonconv={iv['id_nonconverged']}) exact_cov={ex[0]:.1%} (W={ex[2]:.3f}) all_cov={iv['id_cov95_reads']:.1%} (W={iv['id_median_width']:.3f}) fam={iv['n_fams_reported']} (multi={iv['n_fams_multi']} cont={iv['fam_containment']:.1%}/{iv['fam_multi_containment']:.1%})", flush=True)

        collated = ensure_collated_bam(
            src / 'reads.bam',
            TMP / f'collated_{ds}.bam',
            prev_bam=ROOT / f'cache/revision_r4/oarfish_0_14_factorial/sim_r2/{ds}/reads.collated.bam',
        )
        reads_fq = src / 'reads.fastq.gz'
        if not reads_fq.exists():
            reads_fq = src / 'reads.fasta.gz'
        for cat_tag, gtf_path in [('v02_mem', odir / 'assembly.all_members.gtf'), ('v02_rep', odir / 'assembly.gtf')]:
            for cov_mode, mode_label in [('logistic', 'genome_cov'), ('truncation', 'genome_trunc')]:
                qf = run_oarfish_genome(collated, gtf_path, REF, TMP / f'of_{ds}_{cat_tag}_{mode_label}', cov_mode=cov_mode)
                pred_of, _, _ = load_oarfish_pooled(gtf_path, qf)
                qres = eval_quant_single(truth_ic, pred_of)
                results['sim180_oarfish'].append({'dataset': ds, 'profile': profile, 'catalog': cat_tag, 'quantifier': mode_label, **qres})
            if reads_fq.exists():
                tx_fa = TMP / f'tx_{ds}_{cat_tag}.fa'
                extract_tx_fasta(gtf_path, REF, tx_fa)
                qf_tx = run_oarfish_tx(reads_fq, tx_fa, seq_tech, TMP / f'of_{ds}_{cat_tag}_tx_trunc', cov_mode='truncation')
                pred_tx, _, _ = load_oarfish_pooled(gtf_path, qf_tx)
                qres_tx = eval_quant_single(truth_ic, pred_tx)
                results['sim180_oarfish'].append({'dataset': ds, 'profile': profile, 'catalog': cat_tag, 'quantifier': 'tx_trunc', **qres_tx})

        # Pure de novo (zero GTF)
        dn_dir = TMP / f'sim180_dn_{ds}'
        dt_dn = run_assemble(src / 'reads.bam', None, preset, dn_dir, intervals=False)
        ev_tsv = TMP / f'sim180_dn_{ds}.eval.tsv'
        subprocess.run([str(ROOT / 'env/mm/lr/bin/python'), str(ROOT / 'python/eval_gtf.py'), '--truth', str(src / 'truth.gtf'), '--pred', f'v02={dn_dir}/assembly.gtf', '--out', str(ev_tsv)], check=True, stdout=subprocess.DEVNULL)
        df_dn = pd.read_csv(ev_tsv, sep='\t').set_index('metric')
        dn_row = {
            'dataset': ds, 'profile': profile,
            'full50_f1': round(float(df_dn.loc['full', 'f1']), 4),
            'ic_f1': round(float(df_dn.loc['distinct_intron_chain', 'f1']), 4),
            'wall_s': dt_dn,
        }
        results['sim180_denovo'].append(dn_row)
        print(f"  [dn  ] {ds:28s} F50={dn_row['full50_f1']:.4f} IC={dn_row['ic_f1']:.4f} ({dt_dn:.1f}s)", flush=True)

    # 5. Independent 85-gene reserve simulation (Table S4 bottom)
    print('\n=== 5. INDEPENDENT 85-GENE RESERVE SIMULATION ===', flush=True)
    p85 = json.loads((ROOT / 'experiments/revision_r4_2/reserve85_protocol.json').read_text())
    sim85_root = ROOT / p85['output_root']
    roster85 = p85['roster']
    for ds, info in p85['datasets'].items():
        profile = info['profile']
        preset = 'pacbio' if profile == 'high_quality' else 'ont'
        src = sim85_root / ds
        odir = TMP / f'res85_{ds}'
        dt = run_assemble(src / 'reads.bam', src / 'annotation.gtf', preset, odir, intervals=False)
        row, _ = score_sim_dataset(src, roster85, odir, ds)
        row['wall_s'] = dt
        results['reserve85'].append(row)
        print(f"  [85g ] {ds:28s} F50={row['full50_f1']:.4f} IC={row['ic_f1']:.4f} repMARD={row['rep_exp_mard']:.4f} uniMARD={row['rep_uni_mard']:.4f} ({dt:.1f}s)", flush=True)

    (OUT_DIR / 'suite3.json').write_text(json.dumps(results, indent=2))
    shutil.rmtree(TMP, ignore_errors=True)
    print('\n>>> SUITE 3 COMPLETE <<<', flush=True)


if __name__ == '__main__':
    main()
