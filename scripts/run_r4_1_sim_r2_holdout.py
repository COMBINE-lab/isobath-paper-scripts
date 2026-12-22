#!/usr/bin/env python3
"""Single locked post-freeze evaluation of frozen Marlin R4.1 on the prospective 180-gene R2 simulation.

Protocol: experiments/revision_r2/simulation_validation_protocol.json
Datasets: r2_validation_high_quality_r1, r2_validation_high_quality_r2,
          r2_validation_noisy_r1, r2_validation_noisy_r2
Methods:  marlin_r4_1 (frozen d5c025a), bambu 3.12.1, isoquant 4.0.0, stringtie3 3.0.3
Scorer:   Exact R2 registered scoring modules (structural_panels, structural_bootstrap,
          quant_evaluate, abundance_bootstrap) with registered seed 2026091207 (2000 replicates).
"""
import argparse
import collections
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

ROOT = Path('/scratch1/txp-discovery-recomb2027')
sys.path.insert(0, str(ROOT / 'python'))
sys.path.insert(0, str(ROOT / 'scripts'))
from eval_quant import evaluate as quant_evaluate
from quant_utils import chain_key, load_method, load_transcripts, read_count_table
from revision_simulation_metrics import OFF_REGION, abundance_bootstrap, structural_panels
from revision_validation_metrics import structural_bootstrap

MARLIN = ROOT / 'cache/cargo-target-r4/release/marlin'
EXPECTED_SHA256 = '75a0d3680e3da3c3a0d5d5d9c170ea437fd073200a0d270e206609c1f2192ecb'

PROTOCOL_PATH = ROOT / 'experiments/revision_r2/simulation_validation_protocol.json'
REF = ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa'
BAMBU_RSCRIPT = ROOT / 'env/mm/bambu/bin/Rscript'
ISOQUANT_PY = ROOT / 'env/mm/lr/bin/python'
ISOQUANT_LAUNCHER = ROOT / 'scripts/revision_simulation_isoquant.py'
OUTROOT = ROOT / 'cache/revision_r4/holdout_r4_1/sim_r2'
THREADS = 16
BOOTSTRAP = {'n': 2000, 'seed': 2026091207}
METHODS = ['marlin_r4_1', 'bambu', 'isoquant', 'stringtie3']


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def verify_frozen_binary():
    actual = sha256_file(MARLIN)
    if actual != EXPECTED_SHA256:
        raise RuntimeError(f'Frozen binary SHA256 mismatch!\nExpected: {EXPECTED_SHA256}\nActual:   {actual}')
    print(f'[OK] Verified frozen Marlin R4.1 binary SHA256: {actual}', flush=True)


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


def run_method(dataset, profile, source_dir, method):
    platform = 'pacbio' if profile == 'high_quality' else 'ont'
    bam = source_dir / 'reads.bam'
    ann = source_dir / 'annotation.gtf'
    out = OUTROOT / 'runs' / dataset / method
    run_json = out / 'run.json'
    if run_json.exists() and json.loads(run_json.read_text()).get('status') == 'complete':
        print(f'SKIP {dataset}/{method} (complete)', flush=True)
        return json.loads(run_json.read_text())

    out.mkdir(parents=True, exist_ok=True)
    env = {k: v for k, v in os.environ.items() if not k.startswith('MARLIN_')}
    env.update(
        RAYON_NUM_THREADS=str(THREADS),
        OMP_NUM_THREADS='1',
        OPENBLAS_NUM_THREADS='1',
        MKL_NUM_THREADS='1',
        TMPDIR=str(ROOT / 'cache/tmp'),
        PYTHONDONTWRITEBYTECODE='1',
    )
    commands = []
    t0 = time.time()
    if method == 'marlin_r4_1':
        preset = 'r4-pacbio' if platform == 'pacbio' else 'r4-ont'
        cmd = [
            MARLIN, 'assemble',
            '--preset', preset,
            '--bam', bam,
            '--gtf', ann,
            '--genome', REF,
            '--out-dir', out,
            '--threads', str(THREADS),
            '--force',
        ]
        commands.append(timed_cmd(out, 'assemble', cmd, env))
        entry = dict(
            name='marlin_r4_1',
            format='marlin_counts',
            gtf=str(out / 'assembly.lambda64.g0-rep.gtf'),
            counts=str(out / 'assembly.lambda64.g0.counts.tsv'),
            mass=str(out / 'assembly.mass.tsv'),
            fam_gtf=str(out / 'assembly.lambda64.g0-fam.gtf'),
            abundance=str(out / 'assembly.abundance.tsv'),
            **{'lambda': 64, 'prior': 'g0', 'missing_quant_ids_as_zero': {}},
        )
    elif method == 'stringtie3':
        g = out / 'stringtie3.gtf'
        commands.append(timed_cmd(out, 'assemble', ['stringtie', '-L', '-p', str(THREADS), '-G', ann, '-o', g, bam], env))
        entry = dict(name='stringtie3', format='stringtie', gtf=str(g), missing_quant_ids_as_zero={})
    elif method == 'isoquant':
        cfg = out / 'config_cache'
        home = out / 'home'
        cfg.mkdir(parents=True, exist_ok=True)
        home.mkdir(parents=True, exist_ok=True)
        env['TXP_ISOQUANT_CONFIG_DIR'] = str(cfg)
        env['HOME'] = str(home)
        env['XDG_CONFIG_HOME'] = str(cfg)
        dt = 'pacbio_ccs' if platform == 'pacbio' else 'nanopore'
        cmd = [
            ISOQUANT_PY, ISOQUANT_LAUNCHER,
            '--reference', REF,
            '--genedb', ann,
            '--complete_genedb',
            '--bam', bam,
            '--data_type', dt,
            '--threads', str(THREADS),
            '-o', out,
        ]
        commands.append(timed_cmd(out, 'assemble', cmd, env))
        entry = dict(
            name='isoquant',
            format='isoquant',
            gtf=str(out / 'OUT/OUT.transcript_models.gtf'),
            counts=str(out / 'OUT/OUT.discovered_transcript_counts.tsv'),
            missing_quant_ids_as_zero={},
        )
    elif method == 'bambu':
        script = out / 'bambu.R'
        script.write_text(
            'suppressMessages(library(bambu))\n'
            + f'ann <- prepareAnnotations({json.dumps(str(ann))})\n'
            + f'se <- bambu(reads={json.dumps(str(bam))}, annotations=ann, genome={json.dumps(str(REF))}, '
            + f'ncore={THREADS}, discovery=TRUE, quant=TRUE, verbose=FALSE)\n'
            + f'writeBambuOutput(se, path={json.dumps(str(out))})\n'
        )
        commands.append(timed_cmd(out, 'assemble', [BAMBU_RSCRIPT, script], env))
        commands.append(timed_cmd(out, 'expressed_filter', [ISOQUANT_PY, ROOT / 'python/bambu_filter.py', out], env))
        entry = dict(
            name='bambu',
            format='bambu',
            gtf=str(out / 'bambu.expressed.gtf'),
            counts=str(out / 'counts_transcript.txt'),
            missing_quant_ids_as_zero={},
        )
    else:
        raise ValueError(method)

    _, audit, _ = load_method(entry, quantity='native')
    peak_rss = max((c['peak_rss_mb'] for c in commands if c['peak_rss_mb'] is not None), default=None)
    record = dict(
        dataset=dataset,
        profile=profile,
        platform=platform,
        method=method,
        binary_sha256=EXPECTED_SHA256 if method == 'marlin_r4_1' else None,
        status='complete',
        quant_entry=entry,
        quant_audit=audit,
        commands=commands,
        wall_seconds=round(time.time() - t0, 2),
        peak_rss_mb=peak_rss,
    )
    run_json.write_text(json.dumps(record, indent=2, default=str) + '\n')
    print(f'DONE {dataset}/{method} ({record["wall_seconds"]}s, peak {peak_rss} MB)', flush=True)
    return record


def load_marlin_member_multiexon(entry):
    fam = load_transcripts(entry['fam_gtf'])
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
        ck = chain_key(tx)
        if ck is None:
            continue
        pooled[ck] += float(val[tid])
        chain_locus[ck] = loc[tid]
    return dict(pooled), chain_locus


def score_dataset(protocol, dataset, source_dir, records):
    roster = [r for r in protocol['roster'] if r.get('split') == 'validation']
    truth = load_transcripts(source_dir / 'truth.gtf')
    annotation = load_transcripts(source_dir / 'annotation.gtf')
    metadata = pd.read_csv(source_dir / 'truth_counts.tsv', sep='\t').set_index('transcript')
    counts = read_count_table(source_dir / 'truth_reads.tsv', 'transcript', 'reads')

    truth_counts = collections.defaultdict(float)
    for tid, tx in truth.items():
        ck = chain_key(tx)
        if ck is not None:
            truth_counts[ck] += float(counts.get(tid, 0))
    truth_counts = {k: v for k, v in truth_counts.items() if v > 0}

    models = {m: load_transcripts(records[m]['quant_entry']['gtf']) for m in METHODS}
    # Support table (complete_reads per truth transcript if available)
    support_path = source_dir / 'complete_read_support.tsv'
    support = pd.read_csv(support_path, sep='\t') if support_path.exists() else pd.DataFrame(columns=['transcript', 'complete_reads'])

    rows, units, details, pred_details, chain_units = structural_panels(models, truth, annotation, metadata, roster, support)
    ci, diff = structural_bootstrap(units, resampling_unit='registered_gene_region', fixed_units=[OFF_REGION], **BOOTSTRAP)

    # Abundance (native) including both marlin_r4_1 (rep view) and marlin_r4_1_member (member view)
    est_methods = {}
    for m in METHODS:
        vals, _, _ = load_method(records[m]['quant_entry'], quantity='native')
        est_methods[m] = vals
    m_vals, m_chain_locus = load_marlin_member_multiexon(records['marlin_r4_1']['quant_entry'])
    est_methods['marlin_r4_1_member'] = m_vals
    locus2unit = {m_chain_locus[c]: chain_units[c] for c in chain_units if c in m_chain_locus}
    for c in m_vals:
        if c not in chain_units:
            chain_units[c] = locus2unit.get(m_chain_locus.get(c), OFF_REGION)

    fixed_common = set(truth_counts).intersection(*(set(est_methods[m]) for m in ['bambu', 'isoquant', 'stringtie3']))
    quant = quant_evaluate(truth_counts, est_methods, fixed_common)
    qci, qdiff = abundance_bootstrap(truth_counts, est_methods, chain_units, roster, fixed_common, **BOOTSTRAP)

    ds_out = OUTROOT / 'scores' / dataset
    ds_out.mkdir(parents=True, exist_ok=True)
    rows.to_csv(ds_out / 'structure.tsv', sep='\t', index=False, float_format='%.6g')
    ci.to_csv(ds_out / 'structure.ci.tsv', sep='\t', index=False, float_format='%.6g')
    diff.to_csv(ds_out / 'structure.difference_ci.tsv', sep='\t', index=False, float_format='%.6g')
    quant.to_csv(ds_out / 'quant.native.tsv', sep='\t', index=False, float_format='%.6g')
    qci.to_csv(ds_out / 'quant.ci.native.tsv', sep='\t', index=False, float_format='%.6g')
    qdiff.to_csv(ds_out / 'quant.difference_ci.native.tsv', sep='\t', index=False, float_format='%.6g')
    return rows, ci, diff, quant, qci, qdiff


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--score-only', action='store_true')
    ap.add_argument('--no-score', action='store_true')
    ap.add_argument('--methods', default=','.join(METHODS))
    args = ap.parse_args()

    verify_frozen_binary()
    protocol = json.loads(PROTOCOL_PATH.read_text())
    sim_root = ROOT / protocol['output_root']
    OUTROOT.mkdir(parents=True, exist_ok=True)
    run_methods = [m.strip() for m in args.methods.split(',') if m.strip()]

    all_struct = []
    all_quant = []
    all_rt = []

    for ds, info in protocol['datasets'].items():
        source_dir = sim_root / ds
        if not (source_dir / 'reads.bam').exists():
            raise FileNotFoundError(f'Missing prepared dataset BAM: {source_dir / "reads.bam"}')
        records = {}
        for m in run_methods:
            if args.score_only:
                records[m] = json.loads((OUTROOT / 'runs' / ds / m / 'run.json').read_text())
            else:
                records[m] = run_method(ds, info['profile'], source_dir, m)
            all_rt.append(dict(dataset=ds, profile=info['profile'], method=m,
                               wall_seconds=records[m]['wall_seconds'], peak_rss_mb=records[m]['peak_rss_mb']))
        if args.no_score:
            continue
        rows, ci, diff, quant, qci, qdiff = score_dataset(protocol, ds, source_dir, records)
        rows = rows.copy()
        rows.insert(0, 'dataset', ds)
        rows.insert(1, 'profile', info['profile'])
        all_struct.append(rows)
        quant = quant.copy()
        quant.insert(0, 'dataset', ds)
        quant.insert(1, 'profile', info['profile'])
        all_quant.append(quant)

    if args.no_score:
        return

    sdf = pd.concat(all_struct, ignore_index=True)
    qdf = pd.concat(all_quant, ignore_index=True)
    rtdf = pd.DataFrame(all_rt)
    sdf.to_csv(OUTROOT / 'structure_all.tsv', sep='\t', index=False, float_format='%.6g')
    qdf.to_csv(OUTROOT / 'quant_all.tsv', sep='\t', index=False, float_format='%.6g')
    rtdf.to_csv(OUTROOT / 'runtime_all.tsv', sep='\t', index=False, float_format='%.6g')

    print('\n=== PROSPECTIVE 180-GENE R2: Full-50 F1 (all) ===')
    s50 = sdf[(sdf.metric == 'full_transcript') & (sdf.end_tolerance.astype(str) == '50') & (sdf.stratum == 'all')]
    print(s50.pivot(index='dataset', columns='method', values='f1').round(4).to_string())

    print('\n=== PROSPECTIVE 180-GENE R2: Distinct Intron Chain F1 (all) ===')
    sdic = sdf[(sdf.metric == 'distinct_intron_chain') & (sdf.stratum == 'all')]
    print(sdic.pivot(index='dataset', columns='method', values='f1').round(4).to_string())

    print('\n=== PROSPECTIVE 180-GENE R2: Global Expressed Abundance MARD ===')
    qg = qdf[qdf.view == 'global_expressed']
    if len(qg):
        print(qg.pivot(index='dataset', columns='method', values='mard').round(4).to_string())

    print('\n=== PROSPECTIVE 180-GENE R2: Runtime (wall_seconds) ===')
    print(rtdf.pivot(index='dataset', columns='method', values='wall_seconds').to_string())


if __name__ == '__main__':
    main()
