#!/usr/bin/env python3
"""Fresh blinded verification of frozen Marlin R4.2 on TWO completely untouched panels:
  1. Untouched Human UHRR rep2 libraries (ONT R10 cDNA rep2 & PacBio Kinnex rep2) — Guided TUSCO.
  2. Fresh-seed 85-gene R2 Reserve Simulation (ranks 181-265 from experiments/revision_r2/reserves.json,
     zero reads/alignments/scores ever generated previously) — Full-50 F1, DIC F1, and Global MARD
     comparing frozen Marlin R4.2 vs frozen Marlin R4.1, IsoQuant 4.0.0, Bambu 3.12.1, StringTie 3.0.3.
"""
import argparse
import collections
import copy
import datetime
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
from run_tusco_uhrr import load_tusco_genes, load_gtf_transcripts, evaluate_tusco, TUSCO_DIR

MARLIN_R41 = ROOT / 'cache/cargo-target-r4/release/marlin'
MARLIN_R42 = ROOT / 'cache/cargo-target-r42/release/marlin'
REF = ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa'
ANN_HUMAN = ROOT / 'data/wtc11/annotation.gtf'
BAMBU_RSCRIPT = ROOT / 'env/mm/bambu/bin/Rscript'
ISOQUANT_PY = ROOT / 'env/mm/lr/bin/python'
ISOQUANT_LAUNCHER = ROOT / 'scripts/revision_simulation_isoquant.py'
STRINGTIE_BIN = ROOT / 'env/bin/stringtie'
SAMTOOLS_BIN = ROOT / 'env/mm/lr/bin/samtools'
OUT = ROOT / 'cache/revision_r4/r4_2_blinded'
PROTO_DIR = ROOT / 'experiments/revision_r4_2'
PROTO_PATH = PROTO_DIR / 'reserve85_protocol.json'
THREADS = 16
BOOTSTRAP = {'n': 2000, 'seed': 2026121807}
METHODS = ['marlin_r4_2', 'marlin_r4_1', 'bambu', 'isoquant', 'stringtie3']


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def run_cmd(cmd, env=None, log_path=None):
    e = env or os.environ.copy()
    if log_path:
        with open(log_path, 'w') as lg:
            subprocess.run([str(c) for c in cmd], check=True, env=e, stdout=lg, stderr=subprocess.STDOUT)
    else:
        subprocess.run([str(c) for c in cmd], check=True, env=e)


def run_uhrr_rep2_tusco():
    """Blinded Check 1: Untouched Human UHRR rep2 (ONT R10 cDNA rep2 & PB Kinnex rep2)."""
    tdir = OUT / 'uhrr_rep2_tusco'
    tdir.mkdir(parents=True, exist_ok=True)
    tgenes = load_tusco_genes()
    ann_tusco = load_gtf_transcripts(TUSCO_DIR / 'annotation_tusco_regions_guided.gtf')
    tusco_ref = {tid: rec for tid, rec in ann_tusco.items() if rec['gid'] in tgenes}

    env = {k: v for k, v in os.environ.items() if not k.startswith('MARLIN_')}
    env['RAYON_NUM_THREADS'] = str(THREADS)

    reps = {
        'ont_r10_rep2': {
            'loci': ROOT / 'cache/revision_r4/ws5/modern_uhrr/ont_r10_cdna/rep2.loci.jsonl.gz',
            'bam': ROOT / 'data/modern_uhrr/ont_r10_cdna/uhrr_cdna_rep2.bam',
            'plat': 'ont',
            'iq_dt': 'nanopore',
        },
        'pb_kinnex_rep2': {
            'loci': ROOT / 'cache/revision_r4/ws5/modern_uhrr/pb_kinnex/rep2.loci.jsonl.gz',
            'bam': ROOT / 'data/modern_uhrr/pb_kinnex/uhrr_kinnex_rep2.aln.bam',
            'plat': 'pacbio',
            'iq_dt': 'pacbio_ccs',
        },
    }

    rows = []
    for key, info in reps.items():
        # Extract padded TUSCO region BAM for fast StringTie3/IsoQuant evaluation
        reg_bam = tdir / f'{key}.tusco_regions.bam'
        if not reg_bam.exists():
            run_cmd([SAMTOOLS_BIN, 'view', '-b', '-L', TUSCO_DIR / 'tusco_padded50k.bed',
                     '-@', '4', '-o', reg_bam, info['bam']], env=env)
            run_cmd([SAMTOOLS_BIN, 'index', str(reg_bam)], env=env)

        # Marlin R4.1 & R4.2 (whole-transcriptome solve using shipped R4 preset flags)
        for label, mbin in [('marlin_r4_1', MARLIN_R41), ('marlin_r4_2', MARLIN_R42)]:
            pref = tdir / f'{label}_{key}'
            rep_gtf = Path(f'{pref}.lambda64.g0-rep.gtf')
            if not rep_gtf.exists():
                run_cmd([
                    mbin, '--threads', str(THREADS), 'solve-loci',
                    '--loci', info['loci'],
                    '--platform', info['plat'],
                    '--end-anchor', 'bayes', '--bayes-target', 'adaptive',
                    '--candidates', 'observed-chain',
                    '--phase-junction-pairs', 'true',
                    '--catalog-tier', 'off',
                    '--novel-prior', 'embedded-r4',
                    '--out', pref, '--force',
                ], env=env, log_path=tdir / f'{label}_{key}.log')
            for sub in ('all', 'multi'):
                r = evaluate_tusco(rep_gtf, tusco_ref, sub)
                rows.append(dict(dataset=key, method=label, subset=sub, **r))

        # StringTie3 on region BAM + guided region GTF (exact same protocol as run_tusco_uhrr.py)
        st_gtf = tdir / f'stringtie3_{key}.gtf'
        if not st_gtf.exists():
            run_cmd([STRINGTIE_BIN, '-L', '-p', str(THREADS),
                     '-G', TUSCO_DIR / 'annotation_tusco_regions_guided.gtf',
                     '-o', st_gtf, reg_bam], env=env, log_path=tdir / f'stringtie3_{key}.log')
        for sub in ('all', 'multi'):
            r = evaluate_tusco(st_gtf, tusco_ref, sub)
            rows.append(dict(dataset=key, method='stringtie3', subset=sub, **r))

        # IsoQuant 4.0 on region BAM + guided region GTF
        iq_dir = tdir / f'isoquant_{key}'
        iq_gtf = iq_dir / 'OUT/OUT.transcript_models.gtf'
        if not iq_gtf.exists():
            iq_dir.mkdir(parents=True, exist_ok=True)
            iq_env = env.copy()
            iq_env['HOME'] = str(iq_dir / 'home')
            iq_env['XDG_CONFIG_HOME'] = str(iq_dir / 'cfg')
            iq_env['TXP_ISOQUANT_CONFIG_DIR'] = str(iq_dir / 'cfg')
            (iq_dir / 'home').mkdir(exist_ok=True)
            (iq_dir / 'cfg').mkdir(exist_ok=True)
            run_cmd([
                ISOQUANT_PY, ISOQUANT_LAUNCHER,
                '--reference', REF,
                '--genedb', TUSCO_DIR / 'annotation_tusco_regions_guided.gtf',
                '--complete_genedb',
                '--bam', reg_bam,
                '--data_type', info['iq_dt'],
                '--threads', str(THREADS),
                '-o', iq_dir,
            ], env=iq_env, log_path=tdir / f'isoquant_{key}.log')
        for sub in ('all', 'multi'):
            r = evaluate_tusco(iq_gtf, tusco_ref, sub)
            rows.append(dict(dataset=key, method='isoquant', subset=sub, **r))

    df = pd.DataFrame(rows)
    df.to_csv(tdir / 'uhrr_rep2_tusco_summary.tsv', sep='\t', index=False, float_format='%.4g')
    print('\n=== BLINDED CHECK 1: Untouched UHRR rep2 Guided TUSCO ===')
    print(df[['dataset', 'method', 'subset', 'TP_genes', 'n_calls', 'Sn', 'nrPre', 'nrF1', 'FP_struct', 'Redundancy']].to_string(index=False))


def create_reserve85_protocol():
    """Register dated fresh-seed protocol over the 85 untouched genes in reserves.json."""
    PROTO_DIR.mkdir(parents=True, exist_ok=True)
    if PROTO_PATH.exists():
        return json.loads(PROTO_PATH.read_text())
    base = json.loads((ROOT / 'experiments/revision_r2/simulation_protocol.json').read_text())
    reserves = json.loads((ROOT / 'experiments/revision_r2/reserves.json').read_text())['roster']
    assert len(reserves) == 85

    # Deterministic balanced strata assignment matching register_protocol.py:
    # first 17 (20%) calibration controls, remaining 68 split across complete / overannotated / withheld
    roster = []
    for i, g in enumerate(reserves):
        row = copy.deepcopy(g)
        control = i < 17
        j = i if control else (i - 17)
        regime = 'complete' if control else ['complete', 'overannotated', 'withheld'][j % 3]
        row.update(
            split='validation',
            simulation_gene_id=f'R42_reserve_{i:03d}',
            calibration_control=control,
            annotation_regime=regime,
            stratum='calibration' if control else regime,
            depth=[80, 300, 1200][j % 3 if control else (j // 3) % 3],
        )
        roster.append(row)

    proto = copy.deepcopy(base)
    proto['round'] = 'R4_2_reserve85'
    proto['registered'] = datetime.datetime.now(datetime.timezone.utc).isoformat()
    proto['purpose'] = 'Fresh blinded post-freeze verification of Marlin R4.2 on the 85 untouched R2 reserve genes (ranks 181-265)'
    proto['output_root'] = 'experiments/revision_r4_2/reserve85_simulation'
    proto['roster'] = roster
    proto['structure_seeds'] = {'validation': 2026121800}
    proto['datasets'] = {
        'r42_reserve85_high_quality': {
            'profile': 'high_quality',
            'read_seed': 2026121801,
            'replicate': 1,
            'role': 'locked_validation',
            'split': 'validation',
        },
        'r42_reserve85_noisy': {
            'profile': 'noisy',
            'read_seed': 2026121802,
            'replicate': 1,
            'role': 'locked_validation',
            'split': 'validation',
        },
    }
    proto['scoring_amendment']['bootstrap'] = {'replicates': 2000, 'seed': 2026121807}
    PROTO_PATH.write_text(json.dumps(proto, indent=2) + '\n')
    print(f'[OK] Registered fresh 85-gene reserve protocol at {PROTO_PATH}', flush=True)
    return proto


def run_reserve85_methods(proto, methods_to_run):
    sim_root = ROOT / proto['output_root']
    rdir = OUT / 'reserve85'
    rdir.mkdir(parents=True, exist_ok=True)

    env_base = {k: v for k, v in os.environ.items() if not k.startswith('MARLIN_')}
    env_base.update(RAYON_NUM_THREADS=str(THREADS), OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                    MKL_NUM_THREADS='1', TMPDIR=str(ROOT / 'cache/tmp'), PYTHONDONTWRITEBYTECODE='1')

    for ds, info in proto['datasets'].items():
        source_dir = sim_root / ds
        bam = source_dir / 'reads.bam'
        ann = source_dir / 'annotation.gtf'
        platform = 'pacbio' if info['profile'] == 'high_quality' else 'ont'
        for m in methods_to_run:
            out = rdir / 'runs' / ds / m
            rj = out / 'run.json'
            if rj.exists() and json.loads(rj.read_text()).get('status') == 'complete':
                print(f'SKIP reserve85/{ds}/{m}', flush=True)
                continue
            out.mkdir(parents=True, exist_ok=True)
            t0 = time.time()
            env = env_base.copy()
            if m in ('marlin_r4_1', 'marlin_r4_2'):
                mbin = MARLIN_R41 if m == 'marlin_r4_1' else MARLIN_R42
                preset = 'r4-pacbio' if platform == 'pacbio' else 'r4-ont'
                run_cmd([mbin, 'assemble', '--preset', preset, '--bam', bam, '--gtf', ann,
                         '--genome', REF, '--out-dir', out, '--threads', str(THREADS), '--force'],
                        env=env, log_path=out / 'assemble.log')
                entry = dict(name=m, format='marlin_counts',
                             gtf=str(out / 'assembly.lambda64.g0-rep.gtf'),
                             counts=str(out / 'assembly.lambda64.g0.counts.tsv'),
                             mass=str(out / 'assembly.mass.tsv'),
                             fam_gtf=str(out / 'assembly.lambda64.g0-fam.gtf'),
                             abundance=str(out / 'assembly.abundance.tsv'),
                             **{'lambda': 64, 'prior': 'g0', 'missing_quant_ids_as_zero': {}})
            elif m == 'stringtie3':
                g = out / 'stringtie3.gtf'
                run_cmd([STRINGTIE_BIN, '-L', '-p', str(THREADS), '-G', ann, '-o', g, bam],
                        env=env, log_path=out / 'assemble.log')
                entry = dict(name=m, format='stringtie', gtf=str(g), missing_quant_ids_as_zero={})
            elif m == 'isoquant':
                cfg, home = out / 'cfg', out / 'home'
                cfg.mkdir(exist_ok=True); home.mkdir(exist_ok=True)
                env.update(TXP_ISOQUANT_CONFIG_DIR=str(cfg), HOME=str(home), XDG_CONFIG_HOME=str(cfg))
                dt = 'pacbio_ccs' if platform == 'pacbio' else 'nanopore'
                run_cmd([ISOQUANT_PY, ISOQUANT_LAUNCHER, '--reference', REF, '--genedb', ann,
                         '--complete_genedb', '--bam', bam, '--data_type', dt, '--threads', str(THREADS), '-o', out],
                        env=env, log_path=out / 'assemble.log')
                entry = dict(name=m, format='isoquant', gtf=str(out / 'OUT/OUT.transcript_models.gtf'),
                             counts=str(out / 'OUT/OUT.discovered_transcript_counts.tsv'), missing_quant_ids_as_zero={})
            elif m == 'bambu':
                script = out / 'bambu.R'
                script.write_text(
                    'suppressMessages(library(bambu))\n'
                    + f'ann <- prepareAnnotations({json.dumps(str(ann))})\n'
                    + f'se <- bambu(reads={json.dumps(str(bam))}, annotations=ann, genome=Rsamtools::FaFile({json.dumps(str(REF))}), '
                    + f'ncore={THREADS}, discovery=TRUE, quant=TRUE, verbose=FALSE)\n'
                    + f'writeBambuOutput(se, path={json.dumps(str(out))})\n'
                )
                run_cmd([BAMBU_RSCRIPT, script], env=env, log_path=out / 'assemble.log')
                run_cmd([ISOQUANT_PY, ROOT / 'python/bambu_filter.py', out], env=env, log_path=out / 'filter.log')
                entry = dict(name=m, format='bambu', gtf=str(out / 'bambu.expressed.gtf'),
                             counts=str(out / 'counts_transcript.txt'), missing_quant_ids_as_zero={})
            _, audit, _ = load_method(entry, quantity='native')
            rec = dict(dataset=ds, method=m, status='complete', quant_entry=entry, quant_audit=audit,
                       wall_seconds=round(time.time() - t0, 2),
                       binary_sha256=sha256_file(MARLIN_R42) if m == 'marlin_r4_2' else (sha256_file(MARLIN_R41) if m == 'marlin_r4_1' else None))
            rj.write_text(json.dumps(rec, indent=2, default=str) + '\n')
            print(f'DONE reserve85/{ds}/{m} ({rec["wall_seconds"]}s)', flush=True)


def score_reserve85(proto):
    sim_root = ROOT / proto['output_root']
    rdir = OUT / 'reserve85'
    roster = proto['roster']
    all_s, all_q = [], []
    for ds, info in proto['datasets'].items():
        source_dir = sim_root / ds
        truth = load_transcripts(source_dir / 'truth.gtf')
        ann = load_transcripts(source_dir / 'annotation.gtf')
        meta = pd.read_csv(source_dir / 'truth_counts.tsv', sep='\t').set_index('transcript')
        counts = read_count_table(source_dir / 'truth_reads.tsv', 'transcript', 'reads')
        truth_counts = collections.defaultdict(float)
        for tid, tx in truth.items():
            ck = chain_key(tx)
            if ck is not None:
                truth_counts[ck] += float(counts.get(tid, 0))
        truth_counts = {k: v for k, v in truth_counts.items() if v > 0}

        records = {m: json.loads((rdir / 'runs' / ds / m / 'run.json').read_text()) for m in METHODS}
        models = {m: load_transcripts(records[m]['quant_entry']['gtf']) for m in METHODS}
        support = pd.DataFrame(columns=['transcript', 'complete_reads'])
        rows, units, _, _, chain_units = structural_panels(models, truth, ann, meta, roster, support)
        ci, diff = structural_bootstrap(units, resampling_unit='registered_gene_region', fixed_units=[OFF_REGION], **BOOTSTRAP)

        est = {m: load_method(records[m]['quant_entry'], quantity='native')[0] for m in METHODS}
        fixed_common = set(truth_counts).intersection(*(set(est[m]) for m in ['bambu', 'isoquant', 'stringtie3']))
        quant = quant_evaluate(truth_counts, est, fixed_common)
        qci, qdiff = abundance_bootstrap(truth_counts, est, chain_units, roster, fixed_common, **BOOTSTRAP)

        sc = rdir / 'scores' / ds
        sc.mkdir(parents=True, exist_ok=True)
        rows.to_csv(sc / 'structure.tsv', sep='\t', index=False, float_format='%.6g')
        diff.to_csv(sc / 'structure.difference_ci.tsv', sep='\t', index=False, float_format='%.6g')
        quant.to_csv(sc / 'quant.native.tsv', sep='\t', index=False, float_format='%.6g')
        qdiff.to_csv(sc / 'quant.difference_ci.native.tsv', sep='\t', index=False, float_format='%.6g')

        rows.insert(0, 'dataset', ds); all_s.append(rows)
        quant.insert(0, 'dataset', ds); all_q.append(quant)

    sdf = pd.concat(all_s, ignore_index=True)
    qdf = pd.concat(all_q, ignore_index=True)
    sdf.to_csv(rdir / 'structure_all.tsv', sep='\t', index=False, float_format='%.6g')
    qdf.to_csv(rdir / 'quant_all.tsv', sep='\t', index=False, float_format='%.6g')

    print('\n=== BLINDED CHECK 2: Fresh 85-Gene R2 Reserve — Full-50 F1 ===')
    s50 = sdf[(sdf.metric == 'full') & (sdf.end_tolerance.astype(str) == '50') & (sdf.stratum == 'all')]
    print(s50.pivot(index='dataset', columns='method', values='f1').round(4).to_string())
    print('\n=== Fresh 85-Gene R2 Reserve — Distinct Intron Chain F1 ===')
    sdic = sdf[(sdf.metric == 'distinct_intron_chain') & (sdf.stratum == 'all')]
    print(sdic.pivot(index='dataset', columns='method', values='f1').round(4).to_string())
    print('\n=== Fresh 85-Gene R2 Reserve — Expressed Global MARD ===')
    print(qdf[qdf.view == 'expressed_global'].pivot(index='dataset', columns='method', values='mard').round(4).to_string())
    print('\n=== Fresh 85-Gene R2 Reserve — Union Global MARD ===')
    print(qdf[qdf.view == 'union_global'].pivot(index='dataset', columns='method', values='mard').round(4).to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--step', required=True, choices=['rep2', 'prepare85', 'run85', 'score85'])
    ap.add_argument('--methods', default=','.join(METHODS))
    args = ap.parse_args()
    if args.step == 'rep2':
        run_uhrr_rep2_tusco()
    elif args.step == 'prepare85':
        create_reserve85_protocol()
        run_cmd([sys.executable, ROOT / 'scripts/revision_simulation_prepare.py', '--protocol', PROTO_PATH, '--jobs', '2'])
    elif args.step == 'run85':
        proto = create_reserve85_protocol()
        run_reserve85_methods(proto, [m.strip() for m in args.methods.split(',') if m.strip()])
    elif args.step == 'score85':
        proto = create_reserve85_protocol()
        score_reserve85(proto)


if __name__ == '__main__':
    main()
