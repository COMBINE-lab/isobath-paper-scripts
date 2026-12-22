#!/usr/bin/env python3
"""Explicitly labeled post-unblinding bug-fix sensitivity check of frozen Marlin R4.2
on the locked 180-gene R2 simulation and SG-NEx 6-library holdouts.

IMPORTANT (Scientific Integrity):
  - Frozen Marlin R4.1 (d5c025a, tag marlin-r4.1-freeze) remains the strictly blinded,
    pre-registered primary holdout checkpoint on both 180-gene R2 and SG-NEx.
  - This script evaluates frozen Marlin R4.2 (1393c7b, tag marlin-r4.2-freeze) side-by-side
    with locked R4.1 and competitors as an explicitly labeled post-unblinding bug-fix check
    (singleton annotated end-profile rescue), with zero post-freeze tuning.
"""
import argparse
import collections
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path('/scratch1/txp-discovery-recomb2027')
sys.path.insert(0, str(ROOT / 'python'))
sys.path.insert(0, str(ROOT / 'scripts'))
from eval_quant import evaluate as quant_evaluate
from quant_utils import chain_key as q_chain_key, load_method, load_transcripts as q_load_transcripts, normalize, read_count_table
from revision_simulation_metrics import OFF_REGION, abundance_bootstrap, structural_panels
from revision_validation_metrics import structural_bootstrap
from transcript_matching import load_transcripts as tm_load_transcripts, chain_key as tm_chain_key, match_transcripts, known_ids

MARLIN_R42 = ROOT / 'cache/cargo-target-r42/release/marlin'
EXPECTED_R42_SHA256 = '1d318069ae86daeb789878c64b592b72a29c8885a4c68c2173851f45f391ffc7'

R41_SIM_ROOT = ROOT / 'cache/revision_r4/holdout_r4_1/sim_r2'
R41_SGNEX_ROOT = ROOT / 'cache/revision_r4/holdout_r4_1/sgnex'
OUTROOT = ROOT / 'cache/revision_r4/r4_2_post_unblinding'
THREADS = 16

SIM_PROTOCOL = ROOT / 'experiments/revision_r2/simulation_validation_protocol.json'
SIM_REF = ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa'
SIM_BOOTSTRAP = {'n': 2000, 'seed': 2026091207}

SGNEX_REF = ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs.fa'
SGNEX_GTF = {
    'complete': ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs_corrected.gtf',
    'withheld_1729': ROOT / 'cache/revision_r2/sgnex_assay/annotation/withheld_1729.gtf',
    'withheld_2718': ROOT / 'cache/revision_r2/sgnex_assay/annotation/withheld_2718.gtf',
    'withheld_31415': ROOT / 'cache/revision_r2/sgnex_assay/annotation/withheld_31415.gtf',
}
SGNEX_TRUTH = ROOT / 'cache/revision_r2/sgnex_assay/truth'
SGNEX_ANN = ROOT / 'cache/revision_r2/sgnex_assay/annotation'
SGNEX_COMP_ROOT = ROOT / 'experiments/revision_r2/sgnex/competitor_runs'
SGNEX_COMP_SCORES = ROOT / 'experiments/revision_r2/sgnex/scores'

LIBS = {
    'HEYA8_cDNA': ('SGNex_HEYA8_cDNA_replicate1_run4', 'r4-ont', False),
    'HEYA8_directcDNA': ('SGNex_HEYA8_directcDNA_replicate1_run3', 'r4-ont', False),
    'HEYA8_directRNA': ('SGNex_HEYA8_directRNA_replicate1_run1', 'r4-ont', True),
    'HEYA8_PacBio': ('SGNex_HEYA8_PacBio-SMRTcell_replicate4_run1', 'r4-pacbio', False),
    'H9_cDNA': ('SGNex_H9_cDNA_replicate2_run4', 'r4-ont', False),
    'H9_directcDNA': ('SGNex_H9_directcDNA_replicate2_run3', 'r4-ont', False),
}
SIRV_RANGE = (1001, 228019)
LONGSIRV_RANGE = (230020, 363957)
ERCC_RANGE = (364958, 537365)
SIRV_TRUTH = {l: ('sirv_e2.tsv', 'e2_molarity_rel') for l in ['HEYA8_cDNA', 'HEYA8_directcDNA', 'HEYA8_directRNA']}
SIRV_TRUTH.update({l: ('sirv_e0.tsv', 'e0_molarity_amol_ul') for l in ['HEYA8_PacBio', 'H9_cDNA', 'H9_directcDNA']})
HAS_SEQUIN = {'HEYA8_cDNA', 'HEYA8_directcDNA', 'HEYA8_directRNA', 'HEYA8_PacBio'}

_CACHE = {}


def cached_tm(path):
    p = str(path)
    if p not in _CACHE:
        _CACHE[p] = tm_load_transcripts(p)
    return _CACHE[p]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def verify_r42():
    actual = sha256_file(MARLIN_R42)
    if actual != EXPECTED_R42_SHA256:
        raise RuntimeError(f'R4.2 SHA256 mismatch!\nExpected: {EXPECTED_R42_SHA256}\nActual:   {actual}')
    print(f'[OK] Verified frozen Marlin R4.2 binary SHA256: {actual}', flush=True)


def timed_cmd(out_dir, stage, cmd, env):
    t0 = time.time()
    timelog = out_dir / f'{stage}.time'
    logpath = out_dir / f'{stage}.log'
    full = ['/usr/bin/time', '-v', '-o', str(timelog)] + [str(c) for c in cmd]
    with logpath.open('w') as log:
        subprocess.run(full, check=True, env=env, stdout=log, stderr=subprocess.STDOUT)
    peak_kb = None
    if timelog.exists():
        m = re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)', timelog.read_text())
        if m:
            peak_kb = int(m.group(1))
    return dict(
        stage=stage,
        command=[str(c) for c in cmd],
        wall_seconds=round(time.time() - t0, 2),
        peak_rss_mb=round(peak_kb / 1024.0, 1) if peak_kb else None,
    )


def make_env():
    env = {k: v for k, v in os.environ.items() if not k.startswith('MARLIN_')}
    env.update(
        RAYON_NUM_THREADS=str(THREADS),
        OMP_NUM_THREADS='1',
        OPENBLAS_NUM_THREADS='1',
        MKL_NUM_THREADS='1',
        TMPDIR=str(ROOT / 'cache/tmp'),
        PYTHONDONTWRITEBYTECODE='1',
    )
    return env


def load_marlin_member_multiexon(entry):
    fam = q_load_transcripts(entry['fam_gtf'])
    ab = pd.read_csv(entry['abundance'], sep='\t', keep_default_na=False)
    ab = ab[(ab['lambda'] == 64) & (ab['prior'] == 'g0') & ab['tier'].isin(['identified', 'representative', 'member'])].copy()
    ab['assigned_read_count'] = ab['assigned_read_count'].astype(float)
    val = ab.set_index('transcript_id')['assigned_read_count']
    loc = ab.set_index('transcript_id')['locus']
    pooled = collections.defaultdict(float)
    chain_locus = {}
    for tid, tx in fam.items():
        if tid not in val.index:
            continue
        ck = q_chain_key(tx)
        if ck is None:
            continue
        pooled[ck] += float(val[tid])
        chain_locus[ck] = loc[tid]
    return dict(pooled), chain_locus


def run_and_score_sim_r2(score_only=False):
    protocol = json.loads(SIM_PROTOCOL.read_text())
    sim_root = ROOT / protocol['output_root']
    sim_out = OUTROOT / 'sim_r2'
    sim_out.mkdir(parents=True, exist_ok=True)
    roster = [r for r in protocol['roster'] if r.get('split') == 'validation']

    all_struct, all_quant, all_rt = [], [], []
    methods = ['marlin_r4_2', 'marlin_r4_1', 'bambu', 'isoquant', 'stringtie3']

    for ds, info in protocol['datasets'].items():
        source_dir = sim_root / ds
        profile = info['profile']
        platform = 'pacbio' if profile == 'high_quality' else 'ont'
        out = sim_out / 'runs' / ds / 'marlin_r4_2'
        run_json = out / 'run.json'
        if not score_only and not (run_json.exists() and json.loads(run_json.read_text()).get('status') == 'complete'):
            out.mkdir(parents=True, exist_ok=True)
            preset = 'r4-pacbio' if platform == 'pacbio' else 'r4-ont'
            t0 = time.time()
            cmd = [
                MARLIN_R42, 'assemble',
                '--preset', preset,
                '--bam', source_dir / 'reads.bam',
                '--gtf', source_dir / 'annotation.gtf',
                '--genome', SIM_REF,
                '--out-dir', out,
                '--threads', str(THREADS),
                '--force',
            ]
            cmds = [timed_cmd(out, 'assemble', cmd, make_env())]
            entry = dict(
                name='marlin_r4_2',
                format='marlin_counts',
                gtf=str(out / 'assembly.lambda64.g0-rep.gtf'),
                counts=str(out / 'assembly.lambda64.g0.counts.tsv'),
                mass=str(out / 'assembly.mass.tsv'),
                fam_gtf=str(out / 'assembly.lambda64.g0-fam.gtf'),
                abundance=str(out / 'assembly.abundance.tsv'),
                **{'lambda': 64, 'prior': 'g0', 'missing_quant_ids_as_zero': {}},
            )
            _, audit, _ = load_method(entry, quantity='native')
            peak_rss = max((c['peak_rss_mb'] for c in cmds if c['peak_rss_mb'] is not None), default=None)
            rec = dict(
                dataset=ds, profile=profile, platform=platform, method='marlin_r4_2',
                binary_sha256=EXPECTED_R42_SHA256, status='complete',
                quant_entry=entry, quant_audit=audit, commands=cmds,
                wall_seconds=round(time.time() - t0, 2), peak_rss_mb=peak_rss,
            )
            run_json.write_text(json.dumps(rec, indent=2, default=str) + '\n')
            print(f'DONE sim_r2/{ds}/marlin_r4_2 ({rec["wall_seconds"]}s, peak {peak_rss} MB)', flush=True)

        records = {'marlin_r4_2': json.loads(run_json.read_text())}
        for m in ['marlin_r4_1', 'bambu', 'isoquant', 'stringtie3']:
            records[m] = json.loads((R41_SIM_ROOT / 'runs' / ds / m / 'run.json').read_text())
        for m in methods:
            all_rt.append(dict(dataset=ds, profile=profile, method=m,
                               wall_seconds=records[m]['wall_seconds'], peak_rss_mb=records[m]['peak_rss_mb']))

        truth = q_load_transcripts(source_dir / 'truth.gtf')
        annotation = q_load_transcripts(source_dir / 'annotation.gtf')
        metadata = pd.read_csv(source_dir / 'truth_counts.tsv', sep='\t').set_index('transcript')
        counts = read_count_table(source_dir / 'truth_reads.tsv', 'transcript', 'reads')
        truth_counts = collections.defaultdict(float)
        for tid, tx in truth.items():
            ck = q_chain_key(tx)
            if ck is not None:
                truth_counts[ck] += float(counts.get(tid, 0))
        truth_counts = {k: v for k, v in truth_counts.items() if v > 0}

        models = {m: q_load_transcripts(records[m]['quant_entry']['gtf']) for m in methods}
        support_path = source_dir / 'complete_read_support.tsv'
        support = pd.read_csv(support_path, sep='\t') if support_path.exists() else pd.DataFrame(columns=['transcript', 'complete_reads'])
        rows, units, details, pred_details, chain_units = structural_panels(models, truth, annotation, metadata, roster, support)
        ci, diff = structural_bootstrap(units, resampling_unit='registered_gene_region', fixed_units=[OFF_REGION], **SIM_BOOTSTRAP)

        est_methods = {}
        for m in methods:
            vals, _, _ = load_method(records[m]['quant_entry'], quantity='native')
            est_methods[m] = vals
        for mv in ('marlin_r4_2', 'marlin_r4_1'):
            m_vals, m_chain_locus = load_marlin_member_multiexon(records[mv]['quant_entry'])
            est_methods[f'{mv}_member'] = m_vals
            locus2unit = {m_chain_locus[c]: chain_units[c] for c in chain_units if c in m_chain_locus}
            for c in m_vals:
                if c not in chain_units:
                    chain_units[c] = locus2unit.get(m_chain_locus.get(c), OFF_REGION)

        fixed_common = set(truth_counts).intersection(*(set(est_methods[m]) for m in ['bambu', 'isoquant', 'stringtie3']))
        quant = quant_evaluate(truth_counts, est_methods, fixed_common)
        qci, qdiff = abundance_bootstrap(truth_counts, est_methods, chain_units, roster, fixed_common, **SIM_BOOTSTRAP)

        ds_out = sim_out / 'scores' / ds
        ds_out.mkdir(parents=True, exist_ok=True)
        rows.to_csv(ds_out / 'structure.tsv', sep='\t', index=False, float_format='%.6g')
        ci.to_csv(ds_out / 'structure.ci.tsv', sep='\t', index=False, float_format='%.6g')
        diff.to_csv(ds_out / 'structure.difference_ci.tsv', sep='\t', index=False, float_format='%.6g')
        quant.to_csv(ds_out / 'quant.native.tsv', sep='\t', index=False, float_format='%.6g')
        qci.to_csv(ds_out / 'quant.ci.native.tsv', sep='\t', index=False, float_format='%.6g')
        qdiff.to_csv(ds_out / 'quant.difference_ci.native.tsv', sep='\t', index=False, float_format='%.6g')

        r2 = rows.copy()
        r2.insert(0, 'dataset', ds)
        r2.insert(1, 'profile', profile)
        all_struct.append(r2)
        q2 = quant.copy()
        q2.insert(0, 'dataset', ds)
        q2.insert(1, 'profile', profile)
        all_quant.append(q2)

    sdf = pd.concat(all_struct, ignore_index=True)
    qdf = pd.concat(all_quant, ignore_index=True)
    rtdf = pd.DataFrame(all_rt)
    sdf.to_csv(sim_out / 'structure_all.tsv', sep='\t', index=False, float_format='%.6g')
    qdf.to_csv(sim_out / 'quant_all.tsv', sep='\t', index=False, float_format='%.6g')
    rtdf.to_csv(sim_out / 'runtime_all.tsv', sep='\t', index=False, float_format='%.6g')

    print('\n=== 180-GENE R2 (POST-UNBLINDING CHECK): Full-50 F1 (all) ===')
    s50 = sdf[(sdf.metric == 'full') & (sdf.end_tolerance.astype(str) == '50') & (sdf.stratum == 'all')]
    print(s50.pivot(index='dataset', columns='method', values='f1')[methods].round(4).to_string())

    print('\n=== 180-GENE R2 (POST-UNBLINDING CHECK): Distinct Intron Chain F1 (all) ===')
    sdic = sdf[(sdf.metric == 'distinct_intron_chain') & (sdf.stratum == 'all')]
    print(sdic.pivot(index='dataset', columns='method', values='f1')[methods].round(4).to_string())

    print('\n=== 180-GENE R2 (POST-UNBLINDING CHECK): Expressed Global MARD ===')
    qg = qdf[qdf.view == 'expressed_global']
    print(qg.pivot(index='dataset', columns='method', values='mard')[methods].round(4).to_string())

    print('\n=== 180-GENE R2 (POST-UNBLINDING CHECK): Union Global MARD ===')
    qu = qdf[qdf.view == 'union_global']
    print(qu.pivot(index='dataset', columns='method', values='mard')[methods].round(4).to_string())


def spikein_class(chrom, start):
    if chrom == 'chrIS':
        return 'sequin'
    if chrom == 'SIRVomeERCCome':
        p = start + 1
        if SIRV_RANGE[0] <= p <= SIRV_RANGE[1]:
            return 'sirv'
        if LONGSIRV_RANGE[0] <= p <= LONGSIRV_RANGE[1]:
            return 'longsirv'
        if ERCC_RANGE[0] <= p <= ERCC_RANGE[1]:
            return 'ercc'
    return None


def spikein_subset(txs, classes):
    return {t: v for t, v in txs.items() if spikein_class(v.chrom, v.start) in classes}


def load_truth_conc(fname, col):
    rows = {}
    for r in csv.DictReader(open(SGNEX_TRUTH / fname), delimiter='\t'):
        v = r.get(col, '')
        rows[r['transcript_id']] = (r.get('intron_chain', ''), float(v) if v not in ('', None) else None)
    return rows


def conc_metrics(est, tru, equimolar=False):
    est = np.asarray(est, float)
    tru = np.asarray(tru, float)
    det = est > 0
    out = dict(n=len(est), n_detected=int(det.sum()), frac_detected=float(det.mean()) if len(est) else np.nan)
    if det.sum() < 2:
        return {**out, 'spearman': np.nan, 'mard_logscale': np.nan, 'pair_logfold_median': np.nan}
    out['spearman'] = np.nan if equimolar else float(spearmanr(est, tru).statistic)
    if equimolar:
        u = est[det].mean()
        out['mard_logscale'] = float(np.mean(np.abs(est[det] - u) / (est[det] + u)))
        out['cv'] = float(est[det].std() / est[det].mean())
        out['pair_logfold_median'] = np.nan
    else:
        d = det & (tru > 0)
        log_s = np.mean(np.log(est[d]) - np.log(tru[d]))
        est_hat = np.exp(log_s) * tru
        out['mard_logscale'] = float(np.mean(np.abs(est[d] - est_hat[d]) / (est[d] + est_hat[d])))
        lf = []
        idx = np.where(d)[0]
        for i in range(len(idx)):
            for j in range(i + 1, len(idx)):
                a, b = idx[i], idx[j]
                lf.append(abs(np.log2(est[a] / est[b]) - np.log2(tru[a] / tru[b])))
        out['pair_logfold_median'] = float(np.median(lf)) if lf else np.nan
        out['cv'] = np.nan
    return out


def load_marlin_member_pooled(entry):
    fam = tm_load_transcripts(entry['fam_gtf'])
    ab = pd.read_csv(entry['abundance'], sep='\t', keep_default_na=False)
    ab = ab[(ab['lambda'] == 64) & (ab['prior'] == 'g0') & ab['tier'].isin(['identified', 'representative', 'member'])].copy()
    ab['assigned_read_count'] = ab['assigned_read_count'].astype(float)
    val = ab.set_index('transcript_id')['assigned_read_count']
    pooled = collections.defaultdict(float)
    for tid, tx in fam.items():
        if tid not in val.index:
            continue
        ck = tm_chain_key(tx, include_mono=True)
        pooled[ck] += float(val[tid])
    return dict(pooled)


def run_sgnex_one(assay, regime, lib):
    ds, preset, forward_only = LIBS[lib]
    if assay == 'whole_library':
        bam = ROOT / f'data/sgnex/bam/{ds}.bam'
    else:
        bam = ROOT / f'cache/revision_r2/sgnex_assay/standalone_bam/{ds}.spikein.bam'
    gtf = SGNEX_GTF[regime]
    out = OUTROOT / 'sgnex/runs' / assay / regime / lib / 'marlin_r4_2'
    run_json = out / 'run.json'
    if run_json.exists() and json.loads(run_json.read_text()).get('status') == 'complete':
        print(f'SKIP sgnex/{assay}/{regime}/{lib} (complete)', flush=True)
        return json.loads(run_json.read_text())

    out.mkdir(parents=True, exist_ok=True)
    env = make_env()
    commands = []
    t0 = time.time()
    if not forward_only:
        cmd = [
            MARLIN_R42, 'assemble',
            '--preset', preset,
            '--bam', bam,
            '--gtf', gtf,
            '--genome', SGNEX_REF,
            '--out-dir', out,
            '--threads', str(THREADS),
            '--force',
        ]
        commands.append(timed_cmd(out, 'assemble', cmd, env))
    else:
        prefix = out / 'assembly'
        loci = out / 'assembly.loci.jsonl.gz'
        stats = out / 'assembly.loci.stats.tsv'
        build_cmd = [
            MARLIN_R42, 'build-loci',
            '--bam', bam, '--gtf', gtf, '--genome', SGNEX_REF,
            '--out', loci, '--stats', stats,
            '--end-overhang-tol', '20', '--junction-correction-tol', '10',
            '--junction-correction-ratio', '5', '--annot-snap-tol', '10',
            '--end-anchor', 'bayes', '--seq-meta', 'true',
            '--discover-novel-loci', 'true', '--library-orientation', 'forward',
            '--threads', str(THREADS), '--force',
        ]
        solve_cmd = [
            MARLIN_R42, 'solve-loci',
            '--loci', loci, '--out', prefix,
            '--lambda', '64', '--cell-jitter-alpha', '0.4',
            '--over-cap-lambda-scale', '16', '--annotated-delta-scale', '0.5',
            '--annotated-unique-read', 'true', '--refine-ends', 'false',
            '--intervals', 'false', '--end-anchor', 'bayes',
            '--bayes-target', 'adaptive', '--candidates', 'observed-chain',
            '--phase-junction-pairs', 'true', '--novel-prior', 'embedded-r4',
            '--catalog-tier', 'off', '--threads', str(THREADS), '--force',
        ]
        commands.append(timed_cmd(out, 'build_loci', build_cmd, env))
        commands.append(timed_cmd(out, 'solve_loci', solve_cmd, env))

    entry = dict(
        name='marlin_r4_2',
        format='marlin_counts',
        gtf=str(out / 'assembly.lambda64.g0-rep.gtf'),
        counts=str(out / 'assembly.lambda64.g0.counts.tsv'),
        mass=str(out / 'assembly.mass.tsv'),
        fam_gtf=str(out / 'assembly.lambda64.g0-fam.gtf'),
        abundance=str(out / 'assembly.abundance.tsv'),
        **{'lambda': 64, 'prior': 'g0', 'missing_quant_ids_as_zero': {}},
    )
    _, audit, _ = load_method(entry, include_mono=True, quantity='native')
    peak_rss = max((c['peak_rss_mb'] for c in commands if c['peak_rss_mb'] is not None), default=None)
    record = dict(
        assay=assay, regime=regime, lib=lib, dataset=ds, preset=preset,
        library_orientation='forward' if forward_only else 'unstranded',
        binary=str(MARLIN_R42), binary_sha256=EXPECTED_R42_SHA256, status='complete',
        bam=str(bam), gtf=str(gtf), quant_entry=entry, quant_audit=audit,
        commands=commands, wall_seconds=round(time.time() - t0, 2), peak_rss_mb=peak_rss,
    )
    run_json.write_text(json.dumps(record, indent=2, default=str) + '\n')
    print(f'DONE sgnex/{assay}/{regime}/{lib} ({record["wall_seconds"]}s, peak {peak_rss} MB)', flush=True)
    return record


def score_sgnex():
    sg_out = OUTROOT / 'sgnex'
    sg_out.mkdir(parents=True, exist_ok=True)
    conc_rows, struct_rows = [], []

    sirv_truth = cached_tm(SGNEX_TRUTH / 'sirv_structure.gtf')
    sirv_mult = collections.Counter(tm_chain_key(t, include_mono=True) for t in sirv_truth.values())
    comp = cached_tm(SGNEX_GTF['complete'])
    seq = {t: v for t, v in comp.items() if v.chrom == 'chrIS'}
    sconc = load_truth_conc('sequin_mixA_v2.tsv', 'mixA_v2_conc')
    seq_mult = collections.Counter(tm_chain_key(t, include_mono=True) for t in seq.values())

    for assay in ['standalone', 'whole_library']:
        for lib in LIBS:
            rec_path = sg_out / 'runs' / assay / 'complete' / lib / 'marlin_r4_2/run.json'
            if rec_path.exists():
                entry = json.loads(rec_path.read_text())['quant_entry']
                fname, col = SIRV_TRUTH[lib]
                equimolar = 'e0' in fname
                sirv_conc = load_truth_conc(fname, col)
                for label, pooled in [
                    ('marlin_r4_2', load_method(entry, include_mono=True, quantity='native')[0]),
                    ('marlin_r4_2_member', load_marlin_member_pooled(entry)),
                ]:
                    spike = {k: v for k, v in pooled.items()
                             if spikein_class(k[0], k[2][1] if k[2][0] == 'mono' else k[2][0][0]) is not None}
                    cpm = normalize(spike)
                    est, tru = [], []
                    for tid, t in sirv_truth.items():
                        ck = tm_chain_key(t, include_mono=True)
                        est.append(cpm.get(ck, 0.0) / sirv_mult[ck])
                        tru.append(sirv_conc[tid][1])
                    m = conc_metrics(est, tru, equimolar=equimolar)
                    conc_rows.append(dict(assay=assay, endpoint='E2star', target='SIRV_' + ('E0' if equimolar else 'E2'),
                                          lib=lib, method=label, **m))
                    if lib in HAS_SEQUIN:
                        est2, tru2 = [], []
                        for tid, t in seq.items():
                            if sconc.get(tid, (None, None))[1] is None:
                                continue
                            ck = tm_chain_key(t, include_mono=True)
                            est2.append(cpm.get(ck, 0.0) / seq_mult[ck])
                            tru2.append(sconc[tid][1])
                        m2 = conc_metrics(est2, tru2, equimolar=False)
                        conc_rows.append(dict(assay=assay, endpoint='E2star', target='sequin_MixA_v2',
                                              lib=lib, method=label, **m2))

            regimes = ['complete', 'withheld_1729', 'withheld_2718', 'withheld_31415'] if assay == 'standalone' else ['complete']
            for regime in regimes:
                rpath = sg_out / 'runs' / assay / regime / lib / 'marlin_r4_2/run.json'
                if not rpath.exists():
                    continue
                entry = json.loads(rpath.read_text())['quant_entry']
                pred_all = tm_load_transcripts(entry['gtf'])
                if lib.startswith('HEYA8') and lib != 'HEYA8_PacBio':
                    present = {'sirv', 'sequin'}
                elif lib == 'HEYA8_PacBio':
                    present = {'sirv', 'sequin', 'ercc', 'longsirv'}
                else:
                    present = {'sirv', 'ercc', 'longsirv'}
                pred = spikein_subset(pred_all, present)
                truth = spikein_subset(comp, present)
                if regime == 'complete':
                    matches = match_transcripts(pred, truth, end_tol=50)
                    tp = len(matches)
                    struct_rows.append(dict(
                        assay=assay, endpoint='S', regime=regime, lib=lib, method='marlin_r4_2',
                        n_pred=len(pred), n_truth=len(truth), tp=tp,
                        precision=tp / len(pred) if pred else np.nan,
                        recall=tp / len(truth) if truth else np.nan,
                        f1=2 * tp / (len(pred) + len(truth)) if (pred or truth) else np.nan,
                        n_withheld=np.nan, n_novel_pred=np.nan,
                    ))
                else:
                    seed = int(regime.split('_')[1])
                    withheld_ids = {l.strip() for l in open(SGNEX_ANN / f'withheld_{seed}.withheld_ids.txt') if l.strip()}
                    ann = cached_tm(SGNEX_ANN / f'withheld_{seed}.gtf')
                    ann_spike = spikein_subset(ann, present)
                    withheld_truth = {t: v for t, v in truth.items() if t in withheld_ids}
                    known = known_ids(pred, ann_spike, end_tol=50)
                    novel_pred = {t: v for t, v in pred.items() if t not in known}
                    matches = match_transcripts(novel_pred, withheld_truth, end_tol=50)
                    tp = len(matches)
                    struct_rows.append(dict(
                        assay=assay, endpoint='D', regime=regime, lib=lib, method='marlin_r4_2',
                        n_pred=len(pred), n_truth=len(truth), tp=tp,
                        precision=tp / len(novel_pred) if novel_pred else np.nan,
                        recall=tp / len(withheld_truth) if withheld_truth else np.nan,
                        f1=2 * tp / (len(novel_pred) + len(withheld_truth)) if (novel_pred or withheld_truth) else np.nan,
                        n_withheld=len(withheld_truth), n_novel_pred=len(novel_pred),
                    ))

    # Merge with R4.1 locked results (which already include competitors)
    r41_conc = pd.read_csv(R41_SGNEX_ROOT / 'E2star_concentration_all.tsv', sep='\t')
    r41_struct = pd.read_csv(R41_SGNEX_ROOT / 'structure_S_D_all.tsv', sep='\t')
    all_conc = pd.concat([r41_conc, pd.DataFrame(conc_rows)], ignore_index=True)
    all_struct = pd.concat([r41_struct, pd.DataFrame(struct_rows)], ignore_index=True)
    all_conc.to_csv(sg_out / 'E2star_concentration_all.tsv', sep='\t', index=False, float_format='%.6g')
    all_struct.to_csv(sg_out / 'structure_S_D_all.tsv', sep='\t', index=False, float_format='%.6g')

    # Endpoint C + runtime if whole_library present
    heya8 = ['HEYA8_cDNA', 'HEYA8_directcDNA', 'HEYA8_directRNA', 'HEYA8_PacBio']
    vecs = {'marlin_r4_2': {}, 'marlin_r4_2_member': {}}
    for lib in heya8:
        mrec = sg_out / 'runs/whole_library/complete' / lib / 'marlin_r4_2/run.json'
        if mrec.exists():
            entry = json.loads(mrec.read_text())['quant_entry']
            hum1 = {k: v for k, v in load_method(entry, include_mono=False, quantity='native')[0].items()
                    if k[0] not in ('chrIS', 'SIRVomeERCCome') and k[2][0] != 'mono' and v > 0}
            hum2 = {k: v for k, v in load_marlin_member_pooled(entry).items()
                    if k[0] not in ('chrIS', 'SIRVomeERCCome') and k[2][0] != 'mono' and v > 0}
            vecs['marlin_r4_2'][lib] = normalize(hum1)
            vecs['marlin_r4_2_member'][lib] = normalize(hum2)
    c_rows = []
    for m in ['marlin_r4_2', 'marlin_r4_2_member']:
        for i in range(len(heya8)):
            for j in range(i + 1, len(heya8)):
                a, b = heya8[i], heya8[j]
                if a not in vecs[m] or b not in vecs[m]:
                    continue
                va, vb = vecs[m][a], vecs[m][b]
                common = sorted(set(va) & set(vb))
                xa = np.array([va[k] for k in common], float)
                xb = np.array([vb[k] for k in common], float)
                xa_c = xa * (1e6 / xa.sum())
                xb_c = xb * (1e6 / xb.sum())
                c_rows.append(dict(
                    endpoint='C', method=m, pair=f'{a}_vs_{b}',
                    n_a=len(va), n_b=len(vb), n_common=len(common),
                    jaccard=len(common) / len(set(va) | set(vb)),
                    common_mard=float(np.mean(np.abs(xa_c - xb_c) / (xa_c + xb_c))),
                    common_spearman=float(spearmanr(xa_c, xb_c).statistic),
                ))
    if c_rows:
        r41_c = pd.read_csv(R41_SGNEX_ROOT / 'concordance_C_all.tsv', sep='\t')
        all_c = pd.concat([r41_c, pd.DataFrame(c_rows)], ignore_index=True)
        all_c.to_csv(sg_out / 'concordance_C_all.tsv', sep='\t', index=False, float_format='%.6g')

    rt_rows = []
    for assay in ['standalone', 'whole_library']:
        for lib in LIBS:
            mrec = sg_out / 'runs' / assay / 'complete' / lib / 'marlin_r4_2/run.json'
            if mrec.exists():
                r = json.loads(mrec.read_text())
                rt_rows.append(dict(assay=assay, lib=lib, method='marlin_r4_2',
                                    wall_seconds=r['wall_seconds'], peak_rss_mb=r['peak_rss_mb']))
    if rt_rows:
        r41_rt = pd.read_csv(R41_SGNEX_ROOT / 'runtime_all.tsv', sep='\t')
        all_rt = pd.concat([r41_rt, pd.DataFrame(rt_rows)], ignore_index=True)
        all_rt.to_csv(sg_out / 'runtime_all.tsv', sep='\t', index=False, float_format='%.6g')

    print('\n=== SG-NEx (POST-UNBLINDING CHECK): Standalone S (Full-50 F1) ===')
    s_df = all_struct[(all_struct.assay == 'standalone') & (all_struct.endpoint == 'S')]
    print(s_df.pivot(index='lib', columns='method', values='f1').round(4).to_string())

    wl_s = all_struct[(all_struct.assay == 'whole_library') & (all_struct.endpoint == 'S')]
    if len(wl_s):
        print('\n=== SG-NEx (POST-UNBLINDING CHECK): Whole-library S (Full-50 F1) ===')
        print(wl_s.pivot(index='lib', columns='method', values='f1').round(4).to_string())

    print('\n=== SG-NEx (POST-UNBLINDING CHECK): Standalone D Mean F1 / P / R (18 runs) ===')
    d_df = all_struct[(all_struct.assay == 'standalone') & (all_struct.endpoint == 'D')]
    print(d_df.groupby('method')[['precision', 'recall', 'f1']].mean().round(4).to_string())

    print('\n=== SG-NEx (POST-UNBLINDING CHECK): Standalone E2* Mean MARD & Non-Equimolar Spearman ===')
    e_st = all_conc[all_conc.assay == 'standalone']
    print(e_st.groupby('method')[['mard_logscale', 'spearman']].mean().round(4).to_string())

    e_wl = all_conc[all_conc.assay == 'whole_library']
    if len(e_wl):
        print('\n=== SG-NEx (POST-UNBLINDING CHECK): Whole-library E2* Mean MARD & Non-Equimolar Spearman ===')
        print(e_wl.groupby('method')[['mard_logscale', 'spearman']].mean().round(4).to_string())

    if c_rows:
        print('\n=== SG-NEx (POST-UNBLINDING CHECK): Whole-library Endpoint C ===')
        print(all_c.groupby('method')[['n_common', 'jaccard', 'common_mard', 'common_spearman']].mean().round(4).to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--suite', required=True, choices=['sim_r2', 'sgnex_standalone', 'sgnex_whole', 'score_sgnex'])
    ap.add_argument('--score-only', action='store_true')
    args = ap.parse_args()

    verify_r42()
    OUTROOT.mkdir(parents=True, exist_ok=True)
    if args.suite == 'sim_r2':
        run_and_score_sim_r2(score_only=args.score_only)
    elif args.suite == 'sgnex_standalone':
        for lib in LIBS:
            for regime in ['complete', 'withheld_1729', 'withheld_2718', 'withheld_31415']:
                run_sgnex_one('standalone', regime, lib)
        score_sgnex()
    elif args.suite == 'sgnex_whole':
        for lib in LIBS:
            run_sgnex_one('whole_library', 'complete', lib)
        score_sgnex()
    elif args.suite == 'score_sgnex':
        score_sgnex()


if __name__ == '__main__':
    main()
