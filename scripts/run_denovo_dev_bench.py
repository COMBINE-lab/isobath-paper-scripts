#!/usr/bin/env python3
"""Pure annotation-free (de novo, NO GTF) dev benchmark:
  1) Real human UHRR rep1 TUSCO regions (ont_r10, ont_rna004, pb_kinnex) — ZERO GTF
  2) Dev Realistic ONT simulated chr1-8 (T1_realont.bam) — ZERO GTF
  3) Dev LRGASP PacBio simulated chr1 (subset of human.PacBio.sim.splice_hq_ub.bam) — ZERO GTF

Compares:
  - marlin_denovo_r4       (Marlin R4.3, no --gtf, --novel-prior embedded-r4)
  - marlin_denovo_noprior  (Marlin R4.3, no --gtf, --novel-prior none)
  - stringtie3_denovo      (StringTie 3.0.3 -L, no -G)
  - isoquant_denovo        (IsoQuant 4.0.0, no --genedb)
"""
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path('/scratch1/txp-discovery-recomb2027')
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'python'))
from run_tusco_uhrr import load_tusco_genes, load_gtf_transcripts, evaluate_tusco, TUSCO_DIR

MARLIN = ROOT / 'cache/cargo-target-r43/release/marlin'
STRINGTIE3 = ROOT / 'env/bin/stringtie'
SAMTOOLS = ROOT / 'env/mm/lr/bin/samtools'
ISOQUANT_PY = ROOT / 'env/mm/lr/bin/python'
ISOQUANT_LAUNCHER = ROOT / 'scripts/revision_simulation_isoquant.py'
REF = ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa'
OUT = ROOT / 'cache/revision_r4/r4_3_denovo_dev'
THREADS = 16


def base_env():
    env = {k: v for k, v in os.environ.items() if not k.startswith('MARLIN_')}
    env['PATH'] = f"{ROOT / 'env/mm/lr/bin'}:{ROOT / 'env/bin'}:{env.get('PATH', '')}"
    env['RAYON_NUM_THREADS'] = str(THREADS)
    env['OMP_NUM_THREADS'] = '1'
    env['TMPDIR'] = str(ROOT / 'cache/tmp')
    return env


def run_cmd(cmd, log_path, env=None):
    t0 = time.time()
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open('w') as f:
        res = subprocess.run([str(c) for c in cmd], stdout=f, stderr=subprocess.STDOUT, env=env or base_env())
    if res.returncode != 0:
        tail = log_path.read_text()[-2000:]
        raise RuntimeError(f'Command failed ({res.returncode}): {cmd}\n{tail}')
    return time.time() - t0


def run_marlin_denovo(bam: Path, out_dir: Path, is_ont: bool, library_forward: bool = False):
    out_dir.mkdir(parents=True, exist_ok=True)
    loci = out_dir / 'denovo.loci.jsonl.gz'
    stats = out_dir / 'denovo.loci.stats.tsv'
    if not loci.exists():
        cmd = [
            MARLIN, 'build-loci',
            '--bam', bam,
            '--genome', REF,
            '--out', loci,
            '--stats', stats,
            '--end-overhang-tol', '20' if is_ont else '50',
            '--junction-correction-tol', '10',
            '--junction-correction-ratio', '5',
            '--annot-snap-tol', '10' if is_ont else '2',
            '--end-anchor', 'bayes',
            '--seq-meta', 'true',
            '--discover-novel-loci', 'true',
            '--threads', str(THREADS),
            '--force',
        ]
        if not is_ont:
            cmd += ['--junction-correction-motif-gated', 'true', '--junction-correction-canonical-ratio', '20']
        if library_forward:
            cmd += ['--library-orientation', 'forward']
        dt = run_cmd(cmd, out_dir / 'build.log')
        print(f'  [marlin-build] {out_dir.name} ({dt:.1f}s)', flush=True)

    results = {}
    for label, prior_arg in [('marlin_r4', 'embedded-r4'), ('marlin_noprior', 'none')]:
        pref = out_dir / f'solve_{label}'
        rep = Path(f'{pref}.lambda64.g0-rep.gtf')
        if not rep.exists():
            cmd = [
                MARLIN, 'solve-loci',
                '--loci', loci,
                '--out', pref,
                '--lambda', '64',
                '--cell-jitter-alpha', '0.4',
                '--over-cap-lambda-scale', '16' if is_ont else '1',
                '--annotated-delta-scale', '0.5',
                '--annotated-unique-read', 'true',
                '--refine-ends', 'false',
                '--intervals', 'false',
                '--end-anchor', 'bayes',
                '--bayes-target', 'adaptive',
                '--candidates', 'observed-chain',
                '--phase-junction-pairs', 'true',
                '--novel-prior', prior_arg,
                '--catalog-tier', 'off',
                '--threads', str(THREADS),
                '--force',
            ]
            dt = run_cmd(cmd, out_dir / f'{label}.log')
            print(f'  [{label}] {out_dir.name} ({dt:.1f}s)', flush=True)
        results[label] = rep
    # Print calibration summary from marlin_r4
    em_txt = (out_dir / 'solve_marlin_r4.endmodel.txt').read_text().splitlines()[:3]
    ph_txt = [l for l in (out_dir / 'solve_marlin_r4.bayes_phat.txt').read_text().splitlines() if 'pooled' in l]
    print(f'    calib: {em_txt[0][:95]} | {em_txt[1]} | phat: {" ; ".join(ph_txt)}', flush=True)
    return results


def run_stringtie3_denovo(bam: Path, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    gtf = out_dir / 'stringtie3.gtf'
    if not gtf.exists():
        dt = run_cmd([STRINGTIE3, '-L', '-p', str(THREADS), '-o', gtf, bam], out_dir / 'stringtie3.log')
        print(f'  [stringtie3] {out_dir.name} ({dt:.1f}s)', flush=True)
    return gtf


def run_isoquant_denovo(bam: Path, out_dir: Path, is_ont: bool):
    out_dir.mkdir(parents=True, exist_ok=True)
    gtf = out_dir / 'OUT/OUT.transcript_models.gtf'
    if not gtf.exists():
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
            '--reference', REF,
            '--bam', bam,
            '--data_type', dt_arg,
            '--threads', str(THREADS),
            '-o', out_dir,
        ]
        dt = run_cmd(cmd, out_dir / 'isoquant.log', env=env)
        print(f'  [isoquant] {out_dir.name} ({dt:.1f}s)', flush=True)
    return gtf


def eval_sim(truth_gtf: Path, preds: dict, out_tsv: Path):
    cmd = [ISOQUANT_PY, ROOT / 'python/eval_gtf.py', '--truth', truth_gtf, '--out', out_tsv]
    for name, gtf in preds.items():
        cmd += ['--pred', f'{name}={gtf}']
    subprocess.run([str(c) for c in cmd], check=True)
    print(out_tsv.read_text().strip(), flush=True)


def main():
    OUT.mkdir(parents=True, exist_ok=True)

    # 1) UHRR rep1 TUSCO pure de novo (ZERO GTF!)
    print('\n' + '=' * 72)
    print('1) REAL HUMAN UHRR REP1 TUSCO — PURE DE NOVO (ZERO GTF)')
    print('=' * 72, flush=True)
    tgenes = load_tusco_genes()
    ann_tusco = load_gtf_transcripts(TUSCO_DIR / 'annotation_tusco_regions_guided.gtf')
    tusco_ref = {tid: rec for tid, rec in ann_tusco.items() if rec['gid'] in tgenes}

    uhrr_bams = [
        ('ont_r10', TUSCO_DIR / 'ont_r10.tusco_regions.bam', True, False),
        ('ont_rna004', TUSCO_DIR / 'ont_rna004.tusco_regions.bam', True, False),
        ('pb_kinnex', TUSCO_DIR / 'pb_kinnex.tusco_regions.bam', False, False),
    ]
    for plat, bam, is_ont, fwd in uhrr_bams:
        print(f'\n--- UHRR {plat} (pure de novo) ---', flush=True)
        d = OUT / 'uhrr_tusco' / plat
        mres = run_marlin_denovo(bam, d / 'marlin', is_ont=is_ont, library_forward=fwd)
        st_gtf = run_stringtie3_denovo(bam, d / 'stringtie3')
        iq_gtf = run_isoquant_denovo(bam, d / 'isoquant', is_ont=is_ont)
        for name, gtf in [('marlin_r4', mres['marlin_r4']), ('marlin_noprior', mres['marlin_noprior']),
                          ('stringtie3', st_gtf), ('isoquant', iq_gtf)]:
            a = evaluate_tusco(gtf, tusco_ref, 'all')
            m = evaluate_tusco(gtf, tusco_ref, 'multi')
            print(f'  {name:16s} | All: Sn={a["Sn"]:5.2f} nrPre={a["nrPre"]:5.2f} nrF1={a["nrF1"]:5.2f} (TP={a["TP_genes"]:2d}/46 calls={a["n_calls"]:3d}) | ME: Sn={m["Sn"]:5.2f} nrPre={m["nrPre"]:5.2f} nrF1={m["nrF1"]:5.2f} (TP={m["TP_genes"]:2d}/23)', flush=True)

    # 2) Dev LRGASP PacBio chr1 pure de novo
    print('\n' + '=' * 72)
    print('2) DEV LRGASP PACBIO SIMULATED (chr1) — PURE DE NOVO (ZERO GTF)')
    print('=' * 72, flush=True)
    pb_chr1_dir = OUT / 'pb_chr1'
    pb_chr1_dir.mkdir(parents=True, exist_ok=True)
    pb_bam = pb_chr1_dir / 'pb_chr1.bam'
    pb_truth_chr1 = pb_chr1_dir / 'truth_chr1.gtf'
    if not pb_bam.exists():
        src = ROOT / 'data/lrgasp/human_simulation/aln/human.PacBio.sim.splice_hq_ub.bam'
        run_cmd([SAMTOOLS, 'view', '-@', '8', '-b', '-o', pb_bam, src, 'chr1'], pb_chr1_dir / 'subset.log')
        run_cmd([SAMTOOLS, 'index', '-@', '8', pb_bam], pb_chr1_dir / 'index.log')
    if not pb_truth_chr1.exists():
        src_t = ROOT / 'data/lrgasp/human_simulation/ground_truth/truth_expressed.gtf'
        with src_t.open() as fin, pb_truth_chr1.open('w') as fout:
            for line in fin:
                if line.startswith('chr1\t'):
                    fout.write(line)
    mres_pb = run_marlin_denovo(pb_bam, pb_chr1_dir / 'marlin', is_ont=False)
    st_pb = run_stringtie3_denovo(pb_bam, pb_chr1_dir / 'stringtie3')
    iq_pb = run_isoquant_denovo(pb_bam, pb_chr1_dir / 'isoquant', is_ont=False)
    eval_sim(pb_truth_chr1, {**mres_pb, 'stringtie3': st_pb, 'isoquant': iq_pb}, pb_chr1_dir / 'eval.tsv')

    # 3) Dev Realistic ONT simulated chr1-8 pure de novo
    print('\n' + '=' * 72)
    print('3) DEV REALISTIC ONT SIMULATED (chr1-8) — PURE DE NOVO (ZERO GTF)')
    print('=' * 72, flush=True)
    ont_dir = OUT / 't1_realont'
    ont_bam = ROOT / 'cache/revision_r3/phase_diagram/reads/T1_realont.bam'
    ont_truth = ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/truth_chr1-8.gtf'
    mres_ont = run_marlin_denovo(ont_bam, ont_dir / 'marlin', is_ont=True)
    st_ont = run_stringtie3_denovo(ont_bam, ont_dir / 'stringtie3')
    iq_ont = run_isoquant_denovo(ont_bam, ont_dir / 'isoquant', is_ont=True)
    eval_sim(ont_truth, {**mres_ont, 'stringtie3': st_ont, 'isoquant': iq_ont}, ont_dir / 'eval.tsv')


if __name__ == '__main__':
    main()
