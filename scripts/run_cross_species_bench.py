#!/usr/bin/env python3
"""Zero-Shot Cross-Species Generalization Benchmark (Guided held80 + Pure De Novo).

Evaluates Marlin R4.3 (human-trained 36-feature GBDT, ZERO retraining!) vs.
IsoQuant 4.0.0, StringTie 3.0.3, and Bambu 3.12.1 (guided only) on:
  1) Drosophila melanogaster (BDGP6.54, compact genome): fly.hifi, fly.ns_cdna
  2) Danio rerio (GRCz11, non-mammalian vertebrate):     zebrafish.hifi, zebrafish.ns_cdna
  3) Mus musculus (GRCm39 / GENCODE vM39):               mouse.hifi, mouse.ns_cdna
  4) Real Experimental Mouse (PacBio FLNC, ONT R10 cDNA, ONT RNA004 dRNA)

Regimes:
  - held80: 20%-withheld reference annotation (guided discovery + known/novel breakdown)
  - denovo: pure annotation-free (ZERO GTF)
"""
import argparse
import collections
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path('/scratch1/txp-discovery-recomb2027')
sys.path.insert(0, str(ROOT / 'python'))
from quant_utils import chain_key, load_transcripts

MARLIN = ROOT / 'cache/cargo-target-r43/release/marlin'
STRINGTIE3 = ROOT / 'env/bin/stringtie'
BAMBU_RSCRIPT = ROOT / 'env/mm/bambu/bin/Rscript'
ISOQUANT_PY = ROOT / 'env/mm/lr/bin/python'
ISOQUANT_LAUNCHER = ROOT / 'scripts/revision_simulation_isoquant.py'
BASE = ROOT / 'cache/revision_r4/cross_species'
OUT = BASE / 'runs'
THREADS = 16


def base_env():
    env = {k: v for k, v in os.environ.items() if not k.startswith('MARLIN_')}
    env['PATH'] = f"{ROOT / 'env/mm/lr/bin'}:{ROOT / 'env/bin'}:{env.get('PATH', '')}"
    env['RAYON_NUM_THREADS'] = str(THREADS)
    env['OMP_NUM_THREADS'] = '1'
    env['OPENBLAS_NUM_THREADS'] = '1'
    env['MKL_NUM_THREADS'] = '1'
    env['TMPDIR'] = str(ROOT / 'cache/tmp')
    env['PYTHONDONTWRITEBYTECODE'] = '1'
    return env


def run_cmd(cmd, log_path: Path, env=None):
    t0 = time.time()
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open('w') as f:
        res = subprocess.run([str(c) for c in cmd], stdout=f, stderr=subprocess.STDOUT, env=env or base_env())
    if res.returncode != 0:
        tail = log_path.read_text()[-2000:]
        raise RuntimeError(f'Command failed ({res.returncode}): {cmd}\n{tail}')
    return round(time.time() - t0, 2)


def run_marlin(bam: Path, genome: Path, gtf: Path | None, out_dir: Path, is_ont: bool, forward_only: bool = False):
    lam = '64' if gtf is not None else '8'
    rep = out_dir / f'assembly.lambda{lam}.g0-rep.gtf'
    meta = out_dir / 'timing.json'
    if rep.exists() and meta.exists():
        return rep, json.loads(meta.read_text())['wall_seconds']
    out_dir.mkdir(parents=True, exist_ok=True)
    preset = 'r4-ont' if is_ont else 'r4-pacbio'
    cmd = [
        MARLIN, 'assemble',
        '--preset', preset,
        '--bam', bam,
        '--genome', genome,
        '--out-dir', out_dir,
        '--threads', str(THREADS),
        '--force',
    ]
    if gtf is not None:
        cmd += ['--gtf', gtf]
    if forward_only:
        cmd += ['--library-orientation', 'forward']
    dt = run_cmd(cmd, out_dir / 'marlin.log')
    meta.write_text(json.dumps({'wall_seconds': dt}) + '\n')
    print(f'  [marlin]     {out_dir.relative_to(OUT)} ({dt:.1f}s)', flush=True)
    return rep, dt


def run_stringtie3(bam: Path, gtf: Path | None, out_dir: Path):
    out_gtf = out_dir / 'stringtie3.gtf'
    meta = out_dir / 'timing.json'
    if out_gtf.exists() and meta.exists():
        return out_gtf, json.loads(meta.read_text())['wall_seconds']
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [STRINGTIE3, '-L', '-p', str(THREADS), '-o', out_gtf]
    if gtf is not None:
        cmd += ['-G', gtf]
    cmd.append(bam)
    dt = run_cmd(cmd, out_dir / 'stringtie3.log')
    meta.write_text(json.dumps({'wall_seconds': dt}) + '\n')
    print(f'  [stringtie3] {out_dir.relative_to(OUT)} ({dt:.1f}s)', flush=True)
    return out_gtf, dt


def run_isoquant(bam: Path, genome: Path, gtf: Path | None, out_dir: Path, is_ont: bool):
    out_gtf = out_dir / 'OUT/OUT.transcript_models.gtf'
    meta = out_dir / 'timing.json'
    if out_gtf.exists() and meta.exists():
        return out_gtf, json.loads(meta.read_text())['wall_seconds']
    out_dir.mkdir(parents=True, exist_ok=True)
    env = base_env()
    cfg = out_dir / 'cfg'
    home = out_dir / 'home'
    cfg.mkdir(parents=True, exist_ok=True)
    home.mkdir(parents=True, exist_ok=True)
    env['TXP_ISOQUANT_CONFIG_DIR'] = str(cfg)
    env['HOME'] = str(home)
    env['XDG_CONFIG_HOME'] = str(cfg)
    dt_arg = 'nanopore' if is_ont else 'pacbio_ccs'
    cmd = [
        ISOQUANT_PY, ISOQUANT_LAUNCHER,
        '--reference', genome,
        '--bam', bam,
        '--data_type', dt_arg,
        '--threads', str(THREADS),
        '-o', out_dir,
    ]
    if gtf is not None:
        cmd += ['--genedb', gtf, '--complete_genedb']
    dt = run_cmd(cmd, out_dir / 'isoquant.log', env=env)
    meta.write_text(json.dumps({'wall_seconds': dt}) + '\n')
    print(f'  [isoquant]   {out_dir.relative_to(OUT)} ({dt:.1f}s)', flush=True)
    return out_gtf, dt


def run_bambu(bam: Path, genome: Path, gtf: Path, out_dir: Path):
    out_gtf = out_dir / 'bambu.expressed.gtf'
    meta = out_dir / 'timing.json'
    if out_gtf.exists() and meta.exists():
        return out_gtf, json.loads(meta.read_text())['wall_seconds']
    out_dir.mkdir(parents=True, exist_ok=True)
    rscript = out_dir / 'bambu.R'
    rscript.write_text(
        'suppressMessages(library(bambu))\n'
        'suppressMessages(library(Rsamtools))\n'
        f'ann <- prepareAnnotations({json.dumps(str(gtf))})\n'
        f'fa <- FaFile({json.dumps(str(genome))})\n'
        f'se <- bambu(reads={json.dumps(str(bam))}, annotations=ann, genome=fa, '
        f'ncore={THREADS}, discovery=TRUE, quant=TRUE, verbose=FALSE)\n'
        f'writeBambuOutput(se, path={json.dumps(str(out_dir))})\n'
    )
    dt1 = run_cmd([BAMBU_RSCRIPT, rscript], out_dir / 'bambu.log')
    dt2 = run_cmd([ISOQUANT_PY, ROOT / 'python/bambu_filter.py', out_dir], out_dir / 'bambu_filter.log')
    dt = round(dt1 + dt2, 2)
    meta.write_text(json.dumps({'wall_seconds': dt}) + '\n')
    print(f'  [bambu]      {out_dir.relative_to(OUT)} ({dt:.1f}s)', flush=True)
    return out_gtf, dt


def eval_gtf(truth_gtf: Path, pred_gtf: Path, method_name: str, out_tsv: Path, ann_gtf: Path | None = None):
    cmd = [
        ISOQUANT_PY, ROOT / 'python/eval_gtf.py',
        '--truth', truth_gtf,
        '--pred', f'{method_name}={pred_gtf}',
        '--out', out_tsv,
    ]
    if ann_gtf is not None:
        cmd += ['--annotation', ann_gtf]
    subprocess.run([str(c) for c in cmd], check=True, stdout=subprocess.DEVNULL)
    return pd.read_csv(out_tsv, sep='\t')


def run_sim_suite(species_filter=None):
    jobs = [
        ('fly', 'hifi', False),
        ('fly', 'ns_cdna', True),
        ('zebrafish', 'hifi', False),
        ('zebrafish', 'ns_cdna', True),
        ('mouse', 'hifi', False),
        ('mouse', 'ns_cdna', True),
    ]
    if species_filter:
        jobs = [j for j in jobs if j[0] in species_filter]

    all_rows = []
    for sp, tech, is_ont in jobs:
        genome = BASE / 'ref' / sp / 'genome.fa'
        held80 = BASE / 'ref' / sp / 'held80.gtf'
        bam = BASE / 'bams' / f'{sp}.{tech}.bam'
        truth_ge1 = BASE / 'truth' / f'{sp}.{tech}.truth_ge1.gtf'
        truth_ge5 = BASE / 'truth' / f'{sp}.{tech}.truth_ge5.gtf'

        for regime in ['held80', 'denovo']:
            print(f'\n=== {sp}.{tech} [{regime}] ===', flush=True)
            gtf_arg = held80 if regime == 'held80' else None
            rdir = OUT / f'{sp}_{tech}' / regime
            preds = {}
            preds['marlin'] = run_marlin(bam, genome, gtf_arg, rdir / 'marlin', is_ont=is_ont)
            preds['stringtie3'] = run_stringtie3(bam, gtf_arg, rdir / 'stringtie3')
            preds['isoquant'] = run_isoquant(bam, genome, gtf_arg, rdir / 'isoquant', is_ont=is_ont)
            if regime == 'held80':
                try:
                    preds['bambu'] = run_bambu(bam, genome, held80, rdir / 'bambu')
                except Exception as e:
                    print(f'  [WARN] bambu failed on {sp}.{tech}: {e}', flush=True)

            for tlabel, tpath in [('ge1', truth_ge1), ('ge5', truth_ge5)]:
                for mname, (pgtf, wall_s) in preds.items():
                    ev_tsv = rdir / f'eval_{mname}_{tlabel}.tsv'
                    df = eval_gtf(tpath, pgtf, mname, ev_tsv, ann_gtf=gtf_arg)
                    df.insert(0, 'species', sp)
                    df.insert(1, 'tech', tech)
                    df.insert(2, 'regime', regime)
                    df.insert(3, 'truth_set', tlabel)
                    df['wall_seconds'] = wall_s
                    all_rows.append(df)

    if not all_rows:
        return
    res = pd.concat(all_rows, ignore_index=True)
    out_tsv = BASE / 'cross_species_sim_scores.tsv'
    res.to_csv(out_tsv, sep='\t', index=False, float_format='%.6g')

    for tlabel in ['ge1', 'ge5']:
        for metric in ['full', 'distinct_intron_chain']:
            print(f'\n' + '=' * 78)
            print(f'CROSS-SPECIES SIM SUMMARY | truth={tlabel} | metric={metric} (F1)')
            print('=' * 78)
            sub = res[(res.truth_set == tlabel) & (res.metric == metric)]
            piv = sub.pivot_table(index=['species', 'tech', 'regime'], columns='method', values='f1')
            print(piv.round(4).to_string())

    # Novel (20%-withheld) breakdown on held80 (ge5 and ge1)
    for tlabel in ['ge1', 'ge5']:
        sub = res[(res.truth_set == tlabel) & (res.regime == 'held80') & (res.metric == 'full_novel')]
        if not sub.empty:
            print(f'\n=== 20%-WITHHELD NOVEL FULL-50 F1 (truth={tlabel}) ===')
            print(sub.pivot_table(index=['species', 'tech'], columns='method', values='f1').round(4).to_string())


def run_real_mouse():
    print('\n' + '=' * 78)
    print('REAL EXPERIMENTAL MOUSE (PacBio FLNC, ONT R10 cDNA, ONT RNA004 dRNA)')
    print('=' * 78, flush=True)
    genome = BASE / 'ref/mouse/genome.fa'
    full_ann = BASE / 'ref/mouse/annotation.gtf'
    held80 = BASE / 'ref/mouse/held80.gtf'

    # Load GENCODE vM39 complete and held80 intron chains
    print('Loading GENCODE vM39 complete & held80 intron chains...', flush=True)
    comp_txs = load_transcripts(full_ann)
    held_txs = load_transcripts(held80)
    comp_ics = {chain_key(tx) for tx in comp_txs.values() if chain_key(tx) is not None}
    held_ics = {chain_key(tx) for tx in held_txs.values() if chain_key(tx) is not None}
    withheld_ics = comp_ics - held_ics
    print(f'  GENCODE vM39 multi-exon chains: complete={len(comp_ics)}, held80={len(held_ics)}, withheld={len(withheld_ics)}', flush=True)

    libs = [
        ('mouse.pacbio_flnc', False, False),
        ('mouse.cdna_r10', True, False),
        ('mouse.drna004', True, True),
    ]
    rows = []
    called_sets = collections.defaultdict(dict)  # (regime, method) -> {lib: set(ic)}
    for lib, is_ont, fwd in libs:
        bam = BASE / 'bams' / f'{lib}.bam'
        for regime in ['held80', 'denovo']:
            print(f'\n--- {lib} [{regime}] ---', flush=True)
            gtf_arg = held80 if regime == 'held80' else None
            rdir = OUT / lib.replace('.', '_') / regime
            preds = {}
            preds['marlin'] = run_marlin(bam, genome, gtf_arg, rdir / 'marlin', is_ont=is_ont, forward_only=fwd)
            preds['stringtie3'] = run_stringtie3(bam, gtf_arg, rdir / 'stringtie3')
            preds['isoquant'] = run_isoquant(bam, genome, gtf_arg, rdir / 'isoquant', is_ont=is_ont)
            if regime == 'held80':
                try:
                    preds['bambu'] = run_bambu(bam, genome, held80, rdir / 'bambu')
                except Exception as e:
                    print(f'  [WARN] bambu failed on {lib}: {e}', flush=True)
            for mname, (pgtf, wall_s) in preds.items():
                txs = load_transcripts(pgtf)
                me_ics = {chain_key(tx) for tx in txs.values() if chain_key(tx) is not None}
                called_sets[(regime, mname)][lib] = me_ics
                n_me = len(me_ics)
                n_fsm = len(me_ics & comp_ics)
                n_known = len(me_ics & held_ics)
                n_withheld_tp = len(me_ics & withheld_ics)
                n_novel_calls = len(me_ics - held_ics)
                fsm_rate = n_fsm / max(1, n_me)
                novel_val_rate = n_withheld_tp / max(1, n_novel_calls)
                rows.append(dict(
                    lib=lib, regime=regime, method=mname, wall_seconds=wall_s,
                    n_me_chains=n_me, n_fsm_gencode=n_fsm, fsm_rate=fsm_rate,
                    n_withheld_rediscovered=n_withheld_tp, n_novel_calls=n_novel_calls,
                    withheld_prec=novel_val_rate,
                ))
    df = pd.DataFrame(rows)
    df.to_csv(BASE / 'real_mouse_scores.tsv', sep='\t', index=False, float_format='%.6g')
    print('\n=== REAL EXPERIMENTAL MOUSE SUMMARY ===')
    print(df.round(4).to_string(index=False))

    # Cross-platform concordance (3-way & pairwise Jaccard / shared count)
    print('\n=== REAL MOUSE CROSS-PLATFORM CONCORDANCE (PB FLNC vs ONT R10 cDNA vs ONT RNA004) ===')
    for regime in ['held80', 'denovo']:
        for mname in ['marlin', 'isoquant', 'stringtie3', 'bambu']:
            d = called_sets.get((regime, mname), {})
            if len(d) < 3:
                continue
            s_pb, s_cdna, s_drna = d['mouse.pacbio_flnc'], d['mouse.cdna_r10'], d['mouse.drna004']
            inter3 = len(s_pb & s_cdna & s_drna)
            j_pb_cdna = len(s_pb & s_cdna) / max(1, len(s_pb | s_cdna))
            j_pb_drna = len(s_pb & s_drna) / max(1, len(s_pb | s_drna))
            j_cdna_drna = len(s_cdna & s_drna) / max(1, len(s_cdna | s_drna))
            print(f'  [{regime:6s}] {mname:10s} | 3-way shared={inter3:5d} | Jaccard(PB,cDNA)={j_pb_cdna:.4f} (PB,dRNA)={j_pb_drna:.4f} (cDNA,dRNA)={j_cdna_drna:.4f}')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--species', default='fly,zebrafish,mouse')
    ap.add_argument('--skip-real-mouse', action='store_true')
    ap.add_argument('--only-real-mouse', action='store_true')
    args = ap.parse_args()
    if not args.only_real_mouse:
        sp_set = {s.strip() for s in args.species.split(',') if s.strip()}
        run_sim_suite(sp_set)
    if not args.skip_real_mouse:
        run_real_mouse()
