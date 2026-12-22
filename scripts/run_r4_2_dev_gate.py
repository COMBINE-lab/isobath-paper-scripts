#!/usr/bin/env python3
"""Run R4.2 Dev Gate: UHRR rep1 TUSCO + TUSCO-novel, LRGASP PacBio OOCV, Realistic ONT OOCV."""
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path('/scratch1/txp-discovery-recomb2027')
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'python'))
from run_tusco_uhrr import load_tusco_genes, load_gtf_transcripts, evaluate_tusco, TUSCO_DIR

MARLIN = ROOT / 'cache/cargo-target-r42/release/marlin'
OUT = ROOT / 'cache/revision_r4/r4_2_dev_gate'
GBDT_EVEN = ROOT / 'cache/revision_r4/r4_1_dev/gbdt_multi_v2/model_even_cv.json'
GBDT_ODD = ROOT / 'cache/revision_r4/r4_1_dev/gbdt_multi_v2/model_odd_cv.json'
THREADS = 16


def run(cmd):
    print('[RUN]', ' '.join(str(c) for c in cmd), flush=True)
    env = {k: v for k, v in os.environ.items() if not k.startswith('MARLIN_')}
    env['RAYON_NUM_THREADS'] = str(THREADS)
    subprocess.run([str(c) for c in cmd], check=True, env=env)


def solve_loci(loci, out_prefix, over_cap_scale, novel_prior):
    rep = Path(f'{out_prefix}.lambda64.g0-rep.gtf')
    if rep.exists():
        return rep
    cmd = [
        MARLIN, 'solve-loci',
        '--loci', loci,
        '--out', out_prefix,
        '--lambda', '64',
        '--cell-jitter-alpha', '0.4',
        '--over-cap-lambda-scale', str(over_cap_scale),
        '--annotated-delta-scale', '0.5',
        '--annotated-unique-read', 'true',
        '--refine-ends', 'false',
        '--intervals', 'false',
        '--end-anchor', 'bayes',
        '--bayes-target', 'adaptive',
        '--candidates', 'observed-chain',
        '--phase-junction-pairs', 'true',
        '--novel-prior', novel_prior,
        '--catalog-tier', 'off',
        '--threads', str(THREADS),
        '--force',
    ]
    run(cmd)
    return rep


def merge_oocv_gtf(even_gtf, odd_gtf, merged_gtf):
    # even model -> scored on ODD chroms? Wait: check standard convention!
    # model_even_cv was trained on EVEN chroms -> scored on ODD chroms (1,3,5,...),
    # model_odd_cv was trained on ODD chroms -> scored on EVEN chroms (2,4,6,...,X,Y,M)!
    def is_even_chrom(ch):
        s = ch[3:] if ch.startswith('chr') else ch
        if s.isdigit():
            return int(s) % 2 == 0
        return True  # X/Y/M grouped with even in odd_cv

    with open(merged_gtf, 'w') as out:
        for path, want_even in [(odd_gtf, True), (even_gtf, False)]:
            with open(path) as f:
                for line in f:
                    if line.startswith('#') or not line.strip():
                        continue
                    ch = line.split('\t', 1)[0]
                    if is_even_chrom(ch) == want_even:
                        out.write(line)
    return merged_gtf


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    tgenes = load_tusco_genes()
    ann_tusco = load_gtf_transcripts(TUSCO_DIR / 'annotation_tusco_regions_guided.gtf')
    tusco_ref = {tid: rec for tid, rec in ann_tusco.items() if rec['gid'] in tgenes}

    # 1. UHRR rep1 Guided + Cohort + Masked TUSCO-novel
    uhrr_loci = {
        'ont_r10': (ROOT / 'cache/revision_r4/ws5/modern_uhrr/ont_r10_cdna/rep1.loci.jsonl.gz', 16),
        'ont_rna004': (ROOT / 'cache/revision_r4/ws5/modern_uhrr/ont_rna004/rep1.loci.jsonl.gz', 16),
        'pb_kinnex': (ROOT / 'cache/revision_r4/ws5/modern_uhrr/pb_kinnex/rep1.loci.jsonl.gz', 1),
    }
    tusco_results = []
    for plat, (loci, ocs) in uhrr_loci.items():
        rep = solve_loci(loci, OUT / f'uhrr_guided_{plat}', ocs, 'embedded-r4')
        res = {'all': evaluate_tusco(rep, tusco_ref, 'all'), 'multi': evaluate_tusco(rep, tusco_ref, 'multi')}
        tusco_results.append(('guided', f'marlin_r42_{plat}', res))

    # Guided 3-platform cohort
    coh_gtf = OUT / 'uhrr_guided_cohort_3plat.gtf'
    if not coh_gtf.exists():
        run([
            MARLIN, 'solve-cohort',
            '--loci', f"{uhrr_loci['ont_r10'][0]},{uhrr_loci['ont_rna004'][0]},{uhrr_loci['pb_kinnex'][0]}",
            '--names', 'ont_r10,ont_rna004,pb_kinnex',
            '--out', OUT / 'uhrr_guided_cohort_3plat',
            '--threads', str(THREADS),
            '--force',
        ])
    tusco_results.append(('guided', 'marlin_r42_cohort_3plat',
                          {'all': evaluate_tusco(coh_gtf, tusco_ref, 'all'), 'multi': evaluate_tusco(coh_gtf, tusco_ref, 'multi')}))

    # Masked TUSCO-novel
    for plat, (_, ocs) in uhrr_loci.items():
        nloci = TUSCO_DIR / f'marlin_novel_{plat}.loci.jsonl.gz'
        rep = solve_loci(nloci, OUT / f'uhrr_novel_{plat}', ocs, 'embedded-r4')
        res = {'all': evaluate_tusco(rep, tusco_ref, 'all'), 'multi': evaluate_tusco(rep, tusco_ref, 'multi')}
        tusco_results.append(('novel', f'marlin_r42_{plat}', res))

    print('\n=== R4.2 DEV GATE: UHRR rep1 TUSCO (vs R4.1) ===')
    for mode, name, res in tusco_results:
        a, m = res['all'], res['multi']
        print(f'{mode:7s} {name:26s} | All: Sn={a["Sn"]:5.2f} nrPre={a["nrPre"]:5.2f} nrF1={a["nrF1"]:5.2f} (TP={a["TP_genes"]}/46 calls={a["n_calls"]}) | ME: Sn={m["Sn"]:5.2f} nrPre={m["nrPre"]:5.2f} nrF1={m["nrF1"]:5.2f} (TP={m["TP_genes"]}/23)')

    # 2. LRGASP PacBio 2-fold OOCV (w25_j0, w25_jemp, w00_jemp) + Realistic ONT (t1_obs)
    pb_truth = ROOT / 'data/lrgasp/human_simulation/ground_truth/truth_expressed.gtf'
    oocv_jobs = [
        ('pb_w25_j0', ROOT / 'cache/revision_r4/r4_1_dev/pb_jc_test/pb_w25_j0.loci.jsonl.gz', 1, pb_truth,
         ROOT / 'cache/revision_r4/ws1/lrgasp_pacbio_w25/annotation_w25.gtf'),
        ('pb_w25_jemp', ROOT / 'cache/revision_r4/r4_1_dev/pb_jc_test/pb_w25_jemp.loci.jsonl.gz', 1, pb_truth,
         ROOT / 'cache/revision_r4/ws1/lrgasp_pacbio_w25_jemp/annotation_w25_jemp.gtf'),
        ('pb_w00_jemp', ROOT / 'cache/revision_r4/r4_1_dev/pb_jc_test/pb_w00_jemp.loci.jsonl.gz', 1, pb_truth,
         ROOT / 'cache/revision_r4/ws1/lrgasp_pacbio_w00_jemp/annotation_w00_jemp.gtf'),
        ('t1_realont', ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/marlin/t1.loci.jsonl.gz', 16,
         ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/truth_chr1-8.gtf',
         ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/w25_jemp_chr1-8.gtf'),
    ]
    print('\n=== R4.2 DEV GATE: 2-Fold OOCV (PacBio & Realistic ONT) ===')
    for name, loci, ocs, truth_gtf, ann_gtf in oocv_jobs:
        even_rep = solve_loci(loci, OUT / f'{name}_evenM', ocs, str(GBDT_EVEN))
        odd_rep = solve_loci(loci, OUT / f'{name}_oddM', ocs, str(GBDT_ODD))
        merged = merge_oocv_gtf(even_rep, odd_rep, OUT / f'{name}.oocv.rep.gtf')
        ev_out = OUT / f'{name}.oocv.rep.eval.tsv'
        cmd = [sys.executable, str(ROOT / 'python/eval_gtf.py'), '--truth', truth_gtf, '--pred', f'{name}_r42={merged}', '--out', ev_out]
        if ann_gtf.exists():
            cmd += ['--annotation', ann_gtf]
        run(cmd)
        print(f'--- {name} ---')
        print(ev_out.read_text().strip())


if __name__ == '__main__':
    main()
