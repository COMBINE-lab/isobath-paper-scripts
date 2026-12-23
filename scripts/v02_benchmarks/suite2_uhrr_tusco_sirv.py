#!/usr/bin/env python3
"""Suite 2: Re-run on isobath v0.2.0 (v0.2.0):
  1. UHRR Guided TUSCO (5 libs + 3-plat cohort) & Masked TUSCO-novel (3 libs + 3-plat cohort) (Table 2, Table S4 top, Fig 8d-f)
  2. UHRR Pure De Novo TUSCO (5 libs) (Table S6, Fig 11b)
  3. UHRR Orthogonal Corroboration, Replicate Jaccard, Cross-chem Confirmation, Cohort Concordance (Table S3, Fig 8a-c)
  4. UHRR R10 cDNA rep1 E2E assemble timing (Fig 10a)
  5. 4-sample Biological SIRV Cohort (Table S2)
"""
import collections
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
import pysam
from scipy.stats import spearmanr

ROOT = Path(os.environ.get('TXP_ROOT', '/scratch1/txp-discovery-recomb2027'))
sys.path.insert(0, str(ROOT / 'python'))
sys.path.insert(0, str(ROOT / 'scripts'))
from run_tusco_uhrr import evaluate_tusco, load_gtf_transcripts, load_tusco_genes, TUSCO_DIR
from run_sirv_cohort_competitors import REGIMES as SIRV_REGIMES, TRUTH_GTF as SIRV_TRUTH

ISOBATH = Path(os.environ.get('ISOBATH_BIN', 'isobath'))
PY = ROOT / 'env/mm/lr/bin/python'
GENOME = ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa'
ANN_HUMAN = ROOT / 'data/wtc11/annotation.gtf'
POLYA_BED = ROOT / 'data/wtc11/orthogonal/polya_sites.bed'
OUT_DIR = Path(os.environ.get('OUT_DIR', str(ROOT / 'cache/v02_benchmarks')))
OUT_DIR.mkdir(parents=True, exist_ok=True)
TMP = Path('/tmp/v02_suite2')
if TMP.exists():
    shutil.rmtree(TMP)
TMP.mkdir(parents=True)
THREADS = 16


def run_cmd(cmd, timelog: Path | None = None):
    env = dict(os.environ, RAYON_NUM_THREADS=str(THREADS))
    t0 = time.perf_counter()
    full = (['/usr/bin/time', '-v', '-o', str(timelog)] if timelog else []) + [str(c) for c in cmd]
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


def solve_loci(loci: Path, out_prefix: Path, is_ont: bool, denovo: bool = False):
    lam = '16' if denovo else '64'
    prior = 'embedded-denovo' if denovo else 'embedded-r4'
    cand = 'auto' if (is_ont or denovo) else 'observed-chain'
    oc = '4' if (is_ont and not denovo) else '1'
    dt, _ = run_cmd([
        ISOBATH, 'solve-loci', '--loci', loci, '--out', out_prefix,
        '--lambda', lam, '--cell-jitter-alpha', '0.4',
        '--over-cap-lambda-scale', oc,
        '--annotated-delta-scale', '0.5', '--annotated-unique-read', 'true',
        '--refine-ends', 'false', '--intervals', 'false',
        '--end-anchor', 'bayes', '--bayes-target', 'adaptive',
        '--phase-junction-pairs', 'true', '--catalog-tier', 'off',
        '--candidates', cand, '--novel-prior', prior,
        '--threads', THREADS, '--force',
    ])
    return Path(f'{out_prefix}.lambda{lam}.g0-rep.gtf'), dt


def load_polya_sites(bed_path: Path):
    """Load PolyASite 2.0 clusters as sorted midpoint arrays per (chrom, strand)."""
    by_cs = collections.defaultdict(list)
    with open(bed_path) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 6:
                continue
            by_cs[(p[0], p[5])].append((int(p[1]) + int(p[2])) // 2)
    return {k: np.array(sorted(v), dtype=np.int64) for k, v in by_cs.items()}


def near_polya(sites, chrom: str, strand: str, pos: int, tol: int = 50) -> bool:
    arr = sites.get((chrom, strand))
    if arr is None or len(arr) == 0:
        return False
    idx = np.searchsorted(arr, pos)
    if idx < len(arr) and abs(int(arr[idx]) - pos) <= tol:
        return True
    if idx > 0 and abs(int(arr[idx - 1]) - pos) <= tol:
        return True
    return False


CANON_FWD = {('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')}
CANON_REV = {('CT', 'AC'), ('CT', 'GC'), ('GT', 'AT')}


def eval_uhrr_orthogonal(gtf_path: Path, ann_ics: set, polya_sites: dict, fa: pysam.FastaFile):
    txs = load_gtf_transcripts(gtf_path)
    ann_me = 0
    ann_pa = 0
    nov_me = 0
    nov_pa = 0
    nov_canon_ok = 0
    nov_canon_tot = 0
    nov_ics = set()
    valid_refs = set(fa.references)
    for tid, rec in txs.items():
        if not rec['introns']:
            continue
        ck = (rec['chrom'], rec['strand'], rec['introns'])
        pos3 = rec['end'] if rec['strand'] == '+' else rec['start']
        has_pa = near_polya(polya_sites, rec['chrom'], rec['strand'], pos3, tol=50)
        if ck in ann_ics:
            ann_me += 1
            ann_pa += int(has_pa)
        else:
            nov_me += 1
            nov_pa += int(has_pa)
            nov_ics.add(ck)
            if rec['chrom'] in valid_refs:
                ok_all = True
                for s, e in rec['introns']:
                    # s, e are 1-based inclusive intron coordinates
                    if s < 1 or e - s < 3:
                        ok_all = False
                        break
                    d = fa.fetch(rec['chrom'], s - 1, s + 1).upper()
                    a = fa.fetch(rec['chrom'], e - 2, e).upper()
                    motifs = CANON_FWD if rec['strand'] == '+' else CANON_REV
                    if (d, a) not in motifs:
                        ok_all = False
                        break
                nov_canon_tot += 1
                nov_canon_ok += int(ok_all)
    return {
        'ann_me': ann_me,
        'ann_polya': round(ann_pa / ann_me, 4) if ann_me else 0.0,
        'nov_me': nov_me,
        'nov_polya': round(nov_pa / nov_me, 4) if nov_me else 0.0,
        'nov_canon': round(nov_canon_ok / nov_canon_tot, 4) if nov_canon_tot else 0.0,
    }, nov_ics


def score_sirv_gtf(pred_gtf: Path, ann_gtf: Path | None, tag: str):
    out_mono = TMP / f'sirv_{tag}.mono.tsv'
    out_me = TMP / f'sirv_{tag}.me.tsv'
    cmd_base = [str(PY), str(ROOT / 'python/eval_gtf.py'), '--truth', str(SIRV_TRUTH), '--pred', f'm={pred_gtf}', '--end-tol', '50']
    if ann_gtf is not None:
        cmd_base += ['--annotation', str(ann_gtf)]
    run_cmd(cmd_base + ['--include-mono', '--out', str(out_mono)])
    run_cmd(cmd_base + ['--out', str(out_me)])
    df_mono = pd.read_csv(out_mono, sep='\t')
    df_me = pd.read_csv(out_me, sep='\t')
    res = {
        'full50_f1': float(df_mono[df_mono.metric == 'full']['f1'].iloc[0]),
        'full50_rec': float(df_mono[df_mono.metric == 'full']['recall'].iloc[0]),
        'ic_f1': float(df_me[df_me.metric == 'distinct_intron_chain']['f1'].iloc[0]),
    }
    if ann_gtf is not None and 'recall_novel' in df_me.columns:
        res['withheld_ic_rec'] = float(df_me[df_me.metric == 'intron_chain']['recall_novel'].iloc[0])
        res['withheld_ic_prec'] = float(df_me[df_me.metric == 'intron_chain']['prec_novel'].iloc[0])
    return res


def eval_tusco_both(gtf_path: Path, tusco_ref: dict) -> dict:
    return {
        'all': evaluate_tusco(gtf_path, tusco_ref, subset='all'),
        'multi': evaluate_tusco(gtf_path, tusco_ref, subset='multi'),
    }


def main():
    results = {'tusco_guided': [], 'tusco_novel': [], 'tusco_denovo': [], 'uhrr_ortho': [], 'uhrr_repro': {}, 'sirv_cohort': []}
    tgenes = load_tusco_genes()
    ann_tusco = load_gtf_transcripts(TUSCO_DIR / 'annotation_tusco_regions_guided.gtf')
    tusco_ref = {tid: rec for tid, rec in ann_tusco.items() if rec['gid'] in tgenes}

    # 1. UHRR Guided TUSCO + Orthogonal Corroboration (5 libs + 3-plat cohort)
    print('=== 1. UHRR GUIDED TUSCO & ORTHOGONAL CORROBORATION ===', flush=True)
    uhrr_loci = {
        'ont_r10_rep1': (ROOT / 'cache/revision_r4/ws5/modern_uhrr/ont_r10_cdna/rep1.loci.jsonl.gz', True),
        'ont_r10_rep2': (ROOT / 'cache/revision_r4/ws5/modern_uhrr/ont_r10_cdna/rep2.loci.jsonl.gz', True),
        'ont_rna004':   (ROOT / 'cache/revision_r4/ws5/modern_uhrr/ont_rna004/rep1.loci.jsonl.gz', True),
        'pb_kinnex_rep1': (ROOT / 'cache/revision_r4/ws5/modern_uhrr/pb_kinnex/rep1.loci.jsonl.gz', False),
        'pb_kinnex_rep2': (ROOT / 'cache/revision_r4/ws5/modern_uhrr/pb_kinnex/rep2.loci.jsonl.gz', False),
    }
    guided_gtfs = {}
    for name, (loci, is_ont) in uhrr_loci.items():
        gtf, dt = solve_loci(loci, TMP / f'uhrr_g_{name}', is_ont=is_ont, denovo=False)
        guided_gtfs[name] = gtf
        ev = eval_tusco_both(gtf, tusco_ref)
        ev_row = {'sample': name, 'solve_s': dt, **ev}
        results['tusco_guided'].append(ev_row)
        print(f"  [TUSCO guided] {name:16s} All={ev['all']['nrF1']:.2f}% (Sn={ev['all']['Sn']:.2f}% FP={ev['all']['FP_struct']}) ME={ev['multi']['nrF1']:.2f}% ({dt:.1f}s)", flush=True)

    # 3-platform guided cohort
    c3_loci = ','.join(str(uhrr_loci[k][0]) for k in ['pb_kinnex_rep1', 'ont_r10_rep1', 'ont_rna004'])
    c3_pref = TMP / 'uhrr_cohort_3plat'
    dt_c3, _ = run_cmd([
        ISOBATH, 'solve-cohort', '--loci', c3_loci,
        '--names', 'pb_kinnex,ont_r10_cdna,ont_rna004',
        '--novel-prior', 'embedded-r4', '--out', c3_pref,
        '--threads', THREADS, '--force',
    ])
    c3_gtf = Path(f'{c3_pref}.gtf')
    guided_gtfs['cohort_3plat'] = c3_gtf
    ev_c3 = eval_tusco_both(c3_gtf, tusco_ref)
    results['tusco_guided'].append({'sample': 'cohort_3plat', 'solve_s': dt_c3, **ev_c3})
    print(f"  [TUSCO guided] {'cohort_3plat':16s} All={ev_c3['all']['nrF1']:.2f}% ME={ev_c3['multi']['nrF1']:.2f}% ({dt_c3:.1f}s)", flush=True)

    # Orthogonal corroboration (Ann ME, Novel ME, PolyASite 2.0, Canon, Replicate Jaccard)
    print('\n=== 2. UHRR ORTHOGONAL CORROBORATION & REPLICATE JACCARD ===', flush=True)
    ann_all = load_gtf_transcripts(ANN_HUMAN)
    ann_ics = {(r['chrom'], r['strand'], r['introns']) for r in ann_all.values() if r['introns']}
    polya_sites = load_polya_sites(POLYA_BED)
    fa = pysam.FastaFile(str(GENOME))
    nov_ic_sets = {}
    for name in ['ont_r10_rep1', 'ont_r10_rep2', 'ont_rna004', 'pb_kinnex_rep1', 'pb_kinnex_rep2', 'cohort_3plat']:
        ortho, nics = eval_uhrr_orthogonal(guided_gtfs[name], ann_ics, polya_sites, fa)
        nov_ic_sets[name] = nics
        results['uhrr_ortho'].append({'sample': name, **ortho})
        print(f"  [Ortho] {name:16s} annME={ortho['ann_me']:6d} annPA={ortho['ann_polya']:.4f} novME={ortho['nov_me']:5d} novCanon={ortho['nov_canon']:.4f} novPA={ortho['nov_polya']:.4f}", flush=True)
    fa.close()

    def jaccard(a, b):
        return round(len(a & b) / len(a | b), 4) if (a | b) else 0.0
    results['uhrr_repro'] = {
        'ont_r10_rep_jaccard': jaccard(nov_ic_sets['ont_r10_rep1'], nov_ic_sets['ont_r10_rep2']),
        'pb_kinnex_rep_jaccard': jaccard(nov_ic_sets['pb_kinnex_rep1'], nov_ic_sets['pb_kinnex_rep2']),
        'cdna_drna_confirm_from_cdna': round(len(nov_ic_sets['ont_r10_rep1'] & nov_ic_sets['ont_rna004']) / max(1, len(nov_ic_sets['ont_r10_rep1'])), 4),
        'cdna_drna_confirm_from_drna': round(len(nov_ic_sets['ont_r10_rep1'] & nov_ic_sets['ont_rna004']) / max(1, len(nov_ic_sets['ont_rna004'])), 4),
    }
    print(f"  [Repro] {results['uhrr_repro']}", flush=True)

    # 3. UHRR Masked TUSCO-novel (3 libs + 3-plat cohort)
    print('\n=== 3. UHRR MASKED TUSCO-NOVEL ===', flush=True)
    nov_loci = {
        'ont_r10': (TUSCO_DIR / 'marlin_novel_ont_r10.loci.jsonl.gz', True),
        'ont_rna004': (TUSCO_DIR / 'marlin_novel_ont_rna004.loci.jsonl.gz', True),
        'pb_kinnex': (TUSCO_DIR / 'marlin_novel_pb_kinnex.loci.jsonl.gz', False),
    }
    for name, (loci, is_ont) in nov_loci.items():
        gtf, dt = solve_loci(loci, TMP / f'uhrr_nov_{name}', is_ont=is_ont, denovo=False)
        ev = eval_tusco_both(gtf, tusco_ref)
        results['tusco_novel'].append({'sample': name, 'solve_s': dt, **ev})
        print(f"  [TUSCO novel]  {name:16s} All={ev['all']['nrF1']:.2f}% (Sn={ev['all']['Sn']:.2f}% Pre={ev['all']['nrPre']:.2f}%) ME={ev['multi']['nrF1']:.2f}% (Sn={ev['multi']['Sn']:.2f}% Pre={ev['multi']['nrPre']:.2f}%) ({dt:.1f}s)", flush=True)

    cn_loci = ','.join(str(nov_loci[k][0]) for k in ['pb_kinnex', 'ont_r10', 'ont_rna004'])
    cn_pref = TMP / 'uhrr_novel_cohort_3plat'
    dt_cn, _ = run_cmd([
        ISOBATH, 'solve-cohort', '--loci', cn_loci,
        '--names', 'pb_kinnex,ont_r10,ont_rna004',
        '--novel-prior', 'embedded-r4', '--out', cn_pref,
        '--threads', THREADS, '--force',
    ])
    ev_cn = eval_tusco_both(Path(f'{cn_pref}.gtf'), tusco_ref)
    results['tusco_novel'].append({'sample': 'cohort_3plat', 'solve_s': dt_cn, **ev_cn})
    print(f"  [TUSCO novel]  {'cohort_3plat':16s} All={ev_cn['all']['nrF1']:.2f}% ME={ev_cn['multi']['nrF1']:.2f}% (Sn={ev_cn['multi']['Sn']:.2f}% Pre={ev_cn['multi']['nrPre']:.2f}%) ({dt_cn:.1f}s)", flush=True)

    # 4. UHRR Pure De Novo TUSCO (all 5 libs)
    print('\n=== 4. UHRR PURE DE NOVO TUSCO (5 LIBS) ===', flush=True)
    dn_specs = [
        ('ont_r10_rep1', ROOT / 'cache/revision_r4/r4_3_denovo_dev/uhrr_v5/ont_r10/denovo.loci.jsonl.gz', None, True),
        ('ont_rna004', ROOT / 'cache/revision_r4/r4_3_denovo_dev/uhrr_v5/ont_rna004/denovo.loci.jsonl.gz', None, True),
        ('pb_kinnex_rep1', ROOT / 'cache/revision_r4/r4_3_denovo_dev/uhrr_v5/pb_kinnex/denovo.loci.jsonl.gz', None, False),
        ('ont_r10_rep2', None, ROOT / 'cache/revision_r4/r4_2_blinded/uhrr_rep2_tusco/ont_r10_rep2.tusco_regions.bam', True),
        ('pb_kinnex_rep2', None, ROOT / 'cache/revision_r4/r4_2_blinded/uhrr_rep2_tusco/pb_kinnex_rep2.tusco_regions.bam', False),
    ]
    for name, loci, bam, is_ont in dn_specs:
        if loci is not None and loci.exists():
            gtf, dt = solve_loci(loci, TMP / f'uhrr_dn_{name}', is_ont=is_ont, denovo=True)
        else:
            odir = TMP / f'uhrr_dn_{name}_asm'
            dt, _ = run_cmd([
                ISOBATH, 'assemble', '--bam', bam, '--genome', GENOME,
                '--preset', 'ont' if is_ont else 'pacbio',
                '--out-dir', odir, '--threads', THREADS, '--force', '--quiet',
            ])
            gtf = odir / 'assembly.gtf'
        ev = eval_tusco_both(gtf, tusco_ref)
        results['tusco_denovo'].append({'sample': name, 'wall_s': dt, **ev})
        print(f"  [TUSCO denovo] {name:16s} All={ev['all']['nrF1']:.2f}% ME={ev['multi']['nrF1']:.2f}% ({dt:.1f}s)", flush=True)

    # 5. UHRR R10 cDNA rep1 E2E timing (Fig 10a)
    print('\n=== 5. UHRR R10 CDNA REP1 E2E TIMING ===', flush=True)
    dt_e2e, rss_mb = run_cmd([
        ISOBATH, 'assemble',
        '--bam', ROOT / 'data/modern_uhrr/ont_r10_cdna/uhrr_cdna_rep1.bam',
        '--gtf', ANN_HUMAN, '--genome', GENOME,
        '--preset', 'ont', '--out-dir', TMP / 'uhrr_r10_e2e',
        '--threads', THREADS, '--force', '--quiet',
    ], TMP / 'uhrr_r10_e2e.time')
    results['uhrr_r10_e2e'] = {'wall_s': dt_e2e, 'peak_rss_mb': rss_mb}
    print(f"  [UHRR R10 E2E] {dt_e2e:.2f}s | {rss_mb:.1f} MB", flush=True)

    # 6. 4-sample Biological SIRV Cohort (Table S2)
    print('\n=== 6. 4-SAMPLE BIOLOGICAL SIRV COHORT (TABLE S2) ===', flush=True)
    sirv_dir = ROOT / 'cache/revision_r4/ws4/sirv_cohort'
    agg = collections.defaultdict(lambda: {'complete': None, 'withheld': []})
    for rname, ann_gtf in SIRV_REGIMES:
        is_wh = rname != 'complete'
        ann_arg = ann_gtf if is_wh else None
        h1_ont = sirv_dir / f'h1_ont_{rname}.loci.jsonl.gz'
        en_ont = sirv_dir / f'endoderm_ont_{rname}.loci.jsonl.gz'
        h1_pb = sirv_dir / f'h1_pacbio_{rname}.loci.jsonl.gz'
        en_pb = sirv_dir / f'endoderm_pacbio_{rname}.loci.jsonl.gz'

        g_h1, _ = solve_loci(h1_ont, TMP / f'sirv_h1_{rname}', is_ont=True, denovo=False)
        g_en, _ = solve_loci(en_ont, TMP / f'sirv_en_{rname}', is_ont=True, denovo=False)

        c_ont2 = TMP / f'sirv_ont2_{rname}'
        run_cmd([ISOBATH, 'solve-cohort', '--loci', f'{h1_ont},{en_ont}', '--names', 'h1_ont,endo_ont',
                 '--lambda', '256', '--novel-prior', 'embedded-r4', '--out', c_ont2, '--threads', '8', '--force'])
        c_pb2 = TMP / f'sirv_pb2_{rname}'
        run_cmd([ISOBATH, 'solve-cohort', '--loci', f'{h1_pb},{en_pb}', '--names', 'h1_pb,endo_pb',
                 '--novel-prior', 'embedded-r4', '--out', c_pb2, '--threads', '8', '--force'])
        c_all4 = TMP / f'sirv_all4_{rname}'
        run_cmd([ISOBATH, 'solve-cohort', '--loci', f'{h1_pb},{en_pb},{h1_ont},{en_ont}', '--names', 'h1_pb,endo_pb,h1_ont,endo_ont',
                 '--lambda', '256', '--novel-prior', 'embedded-r4', '--out', c_all4, '--threads', '8', '--force'])

        for key, gtf_p in [
            ('single_h1_ont', g_h1),
            ('single_endo_ont', g_en),
            ('cohort_ont2', Path(f'{c_ont2}.gtf')),
            ('cohort_pb2', Path(f'{c_pb2}.gtf')),
            ('cohort_all4', Path(f'{c_all4}.gtf')),
        ]:
            sc = score_sirv_gtf(gtf_p, ann_arg, f'{key}_{rname}')
            if is_wh:
                agg[key]['withheld'].append(sc)
            else:
                agg[key]['complete'] = sc

    for key in ['single_h1_ont', 'single_endo_ont', 'cohort_ont2', 'cohort_pb2', 'cohort_all4']:
        c = agg[key]['complete']
        ws = agg[key]['withheld']
        row = {
            'run': key,
            'comp_full50_f1': round(c['full50_f1'], 4),
            'comp_ic_f1': round(c['ic_f1'], 4),
            'comp_rec': round(c['full50_rec'], 4),
            'wh_full50_f1': round(float(np.mean([w['full50_f1'] for w in ws])), 4),
            'wh_ic_rec': round(float(np.mean([w['withheld_ic_rec'] for w in ws])), 4),
            'wh_ic_prec': round(float(np.mean([w['withheld_ic_prec'] for w in ws])), 4),
        }
        results['sirv_cohort'].append(row)
        print(f"  [SIRV] {key:16s} compF50={row['comp_full50_f1']:.4f} compIC={row['comp_ic_f1']:.4f} compRec={row['comp_rec']:.4f} | whF50={row['wh_full50_f1']:.4f} whICrec={row['wh_ic_rec']:.4f} (P={row['wh_ic_prec']:.4f})", flush=True)

    (OUT_DIR / 'suite2.json').write_text(json.dumps(results, indent=2))
    shutil.rmtree(TMP, ignore_errors=True)
    print('\n>>> SUITE 2 COMPLETE <<<', flush=True)


if __name__ == '__main__':
    main()
