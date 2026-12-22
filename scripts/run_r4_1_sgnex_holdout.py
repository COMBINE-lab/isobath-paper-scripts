#!/usr/bin/env python3
"""Single locked post-freeze evaluation of frozen Marlin R4.1 on SG-NEx holdout.

Binary: /scratch1/txp-discovery-recomb2027/cache/cargo-target-r4/release/marlin
Frozen commit: d5c025a (tag marlin-r4.1-freeze)
Expected SHA256: 75a0d3680e3da3c3a0d5d5d9c170ea437fd073200a0d270e206609c1f2192ecb

Strictly follows experiments/revision_r2/sgnex/protocol.json and Addendum A2
(HEYA8_directRNA uses --library-orientation forward due to native sense-strand RNA
protocol without poly(A) soft-clips). Runs frozen Marlin R4.1 ONCE per library/regime
with locked R4.1 presets (r4-pacbio / r4-ont), then scores all prespecified endpoints:
  - E2*: SIRV E2 / E0 and Sequin Mix A v2 isoform concentration accuracy
  - S:   Complete-annotation Full-50 structural F1 on present spike-ins
  - D:   Withheld-annotation discovery precision/recall/F1 across all 3 seeds (1729, 2718, 31415)
  - C:   HEYA8 cross-protocol human abundance concordance (cDNA / directcDNA / directRNA / PacBio)
  - Runtime & peak RSS on whole-library and standalone runs.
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
from quant_utils import load_method, normalize
from transcript_matching import load_transcripts, chain_key, match_transcripts, known_ids

MARLIN = ROOT / 'cache/cargo-target-r4/release/marlin'
EXPECTED_SHA256 = '75a0d3680e3da3c3a0d5d5d9c170ea437fd073200a0d270e206609c1f2192ecb'

REF = ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs.fa'
GTF = {
    'complete': ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs_corrected.gtf',
    'withheld_1729': ROOT / 'cache/revision_r2/sgnex_assay/annotation/withheld_1729.gtf',
    'withheld_2718': ROOT / 'cache/revision_r2/sgnex_assay/annotation/withheld_2718.gtf',
    'withheld_31415': ROOT / 'cache/revision_r2/sgnex_assay/annotation/withheld_31415.gtf',
}
TRUTH = ROOT / 'cache/revision_r2/sgnex_assay/truth'
ANN = ROOT / 'cache/revision_r2/sgnex_assay/annotation'
COMP_ROOT = ROOT / 'experiments/revision_r2/sgnex/competitor_runs'
COMP_SCORES = ROOT / 'experiments/revision_r2/sgnex/scores'
OUTROOT = ROOT / 'cache/revision_r4/holdout_r4_1/sgnex'
THREADS = 16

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


def cached_transcripts(path):
    p = str(path)
    if p not in _CACHE:
        _CACHE[p] = load_transcripts(p)
    return _CACHE[p]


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


def run_marlin_one(assay, regime, lib):
    ds, preset, forward_only = LIBS[lib]
    if assay == 'whole_library':
        bam = ROOT / f'data/sgnex/bam/{ds}.bam'
    else:
        bam = ROOT / f'cache/revision_r2/sgnex_assay/standalone_bam/{ds}.spikein.bam'
    gtf = GTF[regime]
    out = OUTROOT / 'runs' / assay / regime / lib / 'marlin_r4_1'
    run_json = out / 'run.json'
    if run_json.exists() and json.loads(run_json.read_text()).get('status') == 'complete':
        print(f'SKIP {assay}/{regime}/{lib} (complete)', flush=True)
        return json.loads(run_json.read_text())

    out.mkdir(parents=True, exist_ok=True)
    env = {k: v for k, v in os.environ.items() if not k.startswith('MARLIN_')}
    env.update(
        RAYON_NUM_THREADS=str(THREADS),
        OMP_NUM_THREADS='1',
        OPENBLAS_NUM_THREADS='1',
        MKL_NUM_THREADS='1',
        TMPDIR=str(ROOT / 'cache/tmp'),
    )
    commands = []
    t0 = time.time()
    if not forward_only:
        cmd = [
            MARLIN, 'assemble',
            '--preset', preset,
            '--bam', bam,
            '--gtf', gtf,
            '--genome', REF,
            '--out-dir', out,
            '--threads', str(THREADS),
            '--force',
        ]
        commands.append(timed_cmd(out, 'assemble', cmd, env))
    else:
        # Exact r4-ont stages from crates/marlin/src/assemble.rs PLUS Addendum A2 --library-orientation forward
        prefix = out / 'assembly'
        loci = out / 'assembly.loci.jsonl.gz'
        stats = out / 'assembly.loci.stats.tsv'
        build_cmd = [
            MARLIN, 'build-loci',
            '--bam', bam,
            '--gtf', gtf,
            '--genome', REF,
            '--out', loci,
            '--stats', stats,
            '--end-overhang-tol', '20',
            '--junction-correction-tol', '10',
            '--junction-correction-ratio', '5',
            '--annot-snap-tol', '10',
            '--end-anchor', 'bayes',
            '--seq-meta', 'true',
            '--discover-novel-loci', 'true',
            '--library-orientation', 'forward',
            '--threads', str(THREADS),
            '--force',
        ]
        solve_cmd = [
            MARLIN, 'solve-loci',
            '--loci', loci,
            '--out', prefix,
            '--lambda', '64',
            '--cell-jitter-alpha', '0.4',
            '--over-cap-lambda-scale', '16',
            '--annotated-delta-scale', '0.5',
            '--annotated-unique-read', 'true',
            '--refine-ends', 'false',
            '--intervals', 'false',
            '--end-anchor', 'bayes',
            '--bayes-target', 'adaptive',
            '--candidates', 'observed-chain',
            '--phase-junction-pairs', 'true',
            '--novel-prior', 'embedded-r4',
            '--catalog-tier', 'off',
            '--threads', str(THREADS),
            '--force',
        ]
        commands.append(timed_cmd(out, 'build_loci', build_cmd, env))
        commands.append(timed_cmd(out, 'solve_loci', solve_cmd, env))

    rep_gtf = out / 'assembly.lambda64.g0-rep.gtf'
    fam_gtf = out / 'assembly.lambda64.g0-fam.gtf'
    counts_tsv = out / 'assembly.lambda64.g0.counts.tsv'
    ab_tsv = out / 'assembly.abundance.tsv'
    mass_tsv = out / 'assembly.mass.tsv'

    entry = dict(
        name='marlin_r4_1',
        format='marlin_counts',
        gtf=str(rep_gtf),
        counts=str(counts_tsv),
        mass=str(mass_tsv),
        fam_gtf=str(fam_gtf),
        abundance=str(ab_tsv),
        **{'lambda': 64, 'prior': 'g0', 'missing_quant_ids_as_zero': {}},
    )
    _, audit, _ = load_method(entry, include_mono=True, quantity='native')
    peak_rss = max((c['peak_rss_mb'] for c in commands if c['peak_rss_mb'] is not None), default=None)
    record = dict(
        assay=assay,
        regime=regime,
        lib=lib,
        dataset=ds,
        preset=preset,
        library_orientation='forward' if forward_only else 'unstranded',
        binary=str(MARLIN),
        binary_sha256=EXPECTED_SHA256,
        status='complete',
        bam=str(bam),
        gtf=str(gtf),
        quant_entry=entry,
        quant_audit=audit,
        commands=commands,
        wall_seconds=round(time.time() - t0, 2),
        peak_rss_mb=peak_rss,
    )
    run_json.write_text(json.dumps(record, indent=2, default=str) + '\n')
    print(f'DONE {assay}/{regime}/{lib} ({record["wall_seconds"]}s, peak {peak_rss} MB)', flush=True)
    return record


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


def load_truth_conc(fname, col):
    rows = {}
    for r in csv.DictReader(open(TRUTH / fname), delimiter='\t'):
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
    if not equimolar:
        out['spearman'] = float(spearmanr(est, tru).statistic)
    else:
        out['spearman'] = np.nan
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
    """Member-view abundance ledger pooled by exact chain_key (include_mono=True)."""
    fam = load_transcripts(entry['fam_gtf'])
    ab = pd.read_csv(entry['abundance'], sep='\t', keep_default_na=False)
    ab = ab[(ab['lambda'] == 64) & (ab['prior'] == 'g0') & ab['tier'].isin(['identified', 'representative', 'member'])].copy()
    ab['assigned_read_count'] = ab['assigned_read_count'].astype(float)
    val = ab.set_index('transcript_id')['assigned_read_count']
    pooled = collections.defaultdict(float)
    for tid, tx in fam.items():
        if tid not in val.index:
            continue
        ck = chain_key(tx, include_mono=True)
        pooled[ck] += float(val[tid])
    return dict(pooled)


def score_marlin_concentration(assay, lib):
    rec_path = OUTROOT / 'runs' / assay / 'complete' / lib / 'marlin_r4_1' / 'run.json'
    if not rec_path.exists():
        return []
    entry = json.loads(rec_path.read_text())['quant_entry']
    views = [
        ('marlin_r4_1', load_method(entry, include_mono=True, quantity='native')[0]),
        ('marlin_r4_1_member', load_marlin_member_pooled(entry)),
    ]
    rows = []
    fname, col = SIRV_TRUTH[lib]
    equimolar = 'e0' in fname
    sirv_truth = cached_transcripts(TRUTH / 'sirv_structure.gtf')
    sirv_conc = load_truth_conc(fname, col)
    sirv_mult = collections.Counter(chain_key(t, include_mono=True) for t in sirv_truth.values())

    comp = cached_transcripts(GTF['complete'])
    seq = {t: v for t, v in comp.items() if v.chrom == 'chrIS'}
    sconc = load_truth_conc('sequin_mixA_v2.tsv', 'mixA_v2_conc')
    seq_mult = collections.Counter(chain_key(t, include_mono=True) for t in seq.values())

    for label, pooled in views:
        spike = {k: v for k, v in pooled.items()
                 if spikein_class(k[0], k[2][1] if k[2][0] == 'mono' else k[2][0][0]) is not None}
        cpm = normalize(spike)
        est, tru = [], []
        for tid, t in sirv_truth.items():
            ck = chain_key(t, include_mono=True)
            est.append(cpm.get(ck, 0.0) / sirv_mult[ck])
            tru.append(sirv_conc[tid][1])
        m = conc_metrics(est, tru, equimolar=equimolar)
        rows.append(dict(assay=assay, endpoint='E2star', target='SIRV_' + ('E0' if equimolar else 'E2'),
                         lib=lib, method=label, **m))
        if lib in HAS_SEQUIN:
            est2, tru2 = [], []
            for tid, t in seq.items():
                if sconc.get(tid, (None, None))[1] is None:
                    continue
                ck = chain_key(t, include_mono=True)
                est2.append(cpm.get(ck, 0.0) / seq_mult[ck])
                tru2.append(sconc[tid][1])
            m2 = conc_metrics(est2, tru2, equimolar=False)
            rows.append(dict(assay=assay, endpoint='E2star', target='sequin_MixA_v2',
                             lib=lib, method=label, **m2))
    return rows


def spikein_subset(txs, classes):
    return {t: v for t, v in txs.items() if spikein_class(v.chrom, v.start) in classes}


def score_marlin_structure(assay, lib, regime):
    rec_path = OUTROOT / 'runs' / assay / regime / lib / 'marlin_r4_1' / 'run.json'
    if not rec_path.exists():
        return []
    entry = json.loads(rec_path.read_text())['quant_entry']
    pred_all = load_transcripts(entry['gtf'])
    if lib.startswith('HEYA8') and lib != 'HEYA8_PacBio':
        present = {'sirv', 'sequin'}
    elif lib == 'HEYA8_PacBio':
        present = {'sirv', 'sequin', 'ercc', 'longsirv'}
    else:
        present = {'sirv', 'ercc', 'longsirv'}
    pred = spikein_subset(pred_all, present)
    complete = cached_transcripts(GTF['complete'])
    truth = spikein_subset(complete, present)
    if regime == 'complete':
        matches = match_transcripts(pred, truth, end_tol=50)
        tp = len(matches)
        return [dict(
            assay=assay, endpoint='S', regime=regime, lib=lib, method='marlin_r4_1',
            n_pred=len(pred), n_truth=len(truth), tp=tp,
            precision=tp / len(pred) if pred else np.nan,
            recall=tp / len(truth) if truth else np.nan,
            f1=2 * tp / (len(pred) + len(truth)) if (pred or truth) else np.nan,
            n_withheld=np.nan, n_novel_pred=np.nan,
        )]
    else:
        seed = int(regime.split('_')[1])
        withheld_ids = {l.strip() for l in open(ANN / f'withheld_{seed}.withheld_ids.txt') if l.strip()}
        ann = cached_transcripts(ANN / f'withheld_{seed}.gtf')
        ann_spike = spikein_subset(ann, present)
        withheld_truth = {t: v for t, v in truth.items() if t in withheld_ids}
        known = known_ids(pred, ann_spike, end_tol=50)
        novel_pred = {t: v for t, v in pred.items() if t not in known}
        matches = match_transcripts(novel_pred, withheld_truth, end_tol=50)
        tp = len(matches)
        prec = tp / len(novel_pred) if novel_pred else np.nan
        rec = tp / len(withheld_truth) if withheld_truth else np.nan
        f1 = 2 * tp / (len(novel_pred) + len(withheld_truth)) if (novel_pred or withheld_truth) else np.nan
        return [dict(
            assay=assay, endpoint='D', regime=regime, lib=lib, method='marlin_r4_1',
            n_pred=len(pred), n_truth=len(truth), tp=tp,
            precision=prec, recall=rec, f1=f1,
            n_withheld=len(withheld_truth), n_novel_pred=len(novel_pred),
        )]


def human_multiexon_cpm(pooled):
    hum = {k: v for k, v in pooled.items()
           if k[0] not in ('chrIS', 'SIRVomeERCCome') and k[2][0] != 'mono' and v > 0}
    return normalize(hum)


def score_endpoint_c_concordance():
    """Endpoint C: HEYA8 cross-protocol human multi-exon common-conditional MARD & Spearman."""
    heya8 = ['HEYA8_cDNA', 'HEYA8_directcDNA', 'HEYA8_directRNA', 'HEYA8_PacBio']
    methods = ['marlin_r4_1', 'marlin_r4_1_member', 'stringtie3', 'isoquant', 'bambu']
    vecs = {m: {} for m in methods}
    for lib in heya8:
        mrec = OUTROOT / 'runs/whole_library/complete' / lib / 'marlin_r4_1/run.json'
        if mrec.exists():
            entry = json.loads(mrec.read_text())['quant_entry']
            vecs['marlin_r4_1'][lib] = human_multiexon_cpm(load_method(entry, include_mono=False, quantity='native')[0])
            vecs['marlin_r4_1_member'][lib] = human_multiexon_cpm(load_marlin_member_pooled(entry))
        for comp in ['stringtie3', 'isoquant', 'bambu']:
            crec = COMP_ROOT / 'whole_library/complete' / lib / comp / 'run.json'
            if crec.exists() and json.loads(crec.read_text()).get('status') == 'complete':
                entry = json.loads(crec.read_text())['quant_entry']
                vecs[comp][lib] = human_multiexon_cpm(load_method(entry, include_mono=False, quantity='native')[0])

    rows = []
    for m in methods:
        for i in range(len(heya8)):
            for j in range(i + 1, len(heya8)):
                a, b = heya8[i], heya8[j]
                if a not in vecs[m] or b not in vecs[m]:
                    continue
                va, vb = vecs[m][a], vecs[m][b]
                common = sorted(set(va) & set(vb))
                if len(common) < 2:
                    continue
                xa = np.array([va[k] for k in common], float)
                xb = np.array([vb[k] for k in common], float)
                # Renormalize on common support (common-conditional CPM)
                xa_c = xa * (1e6 / xa.sum())
                xb_c = xb * (1e6 / xb.sum())
                mard = float(np.mean(np.abs(xa_c - xb_c) / (xa_c + xb_c)))
                rho = float(spearmanr(xa_c, xb_c).statistic)
                rows.append(dict(
                    endpoint='C', method=m, pair=f'{a}_vs_{b}',
                    n_a=len(va), n_b=len(vb), n_common=len(common),
                    jaccard=len(common) / len(set(va) | set(vb)),
                    common_mard=mard, common_spearman=rho,
                ))
    return rows


def collect_runtime():
    rows = []
    for assay in ['standalone', 'whole_library']:
        for lib in LIBS:
            mrec = OUTROOT / 'runs' / assay / 'complete' / lib / 'marlin_r4_1/run.json'
            if mrec.exists():
                r = json.loads(mrec.read_text())
                rows.append(dict(assay=assay, lib=lib, method='marlin_r4_1',
                                 wall_seconds=r['wall_seconds'], peak_rss_mb=r['peak_rss_mb']))
            for comp in ['stringtie3', 'isoquant', 'bambu']:
                crec = COMP_ROOT / assay / 'complete' / lib / comp / 'run.json'
                if crec.exists():
                    r = json.loads(crec.read_text())
                    peak = max((c.get('peak_rss_mb') for c in r.get('commands', []) if c.get('peak_rss_mb') is not None), default=None)
                    rows.append(dict(assay=assay, lib=lib, method=comp,
                                     wall_seconds=r.get('wall_seconds'), peak_rss_mb=peak))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--assays', default='standalone,whole_library')
    ap.add_argument('--score-only', action='store_true')
    args = ap.parse_args()

    verify_frozen_binary()
    OUTROOT.mkdir(parents=True, exist_ok=True)
    assays = [a.strip() for a in args.assays.split(',') if a.strip()]

    if not args.score_only:
        if 'standalone' in assays:
            for lib in LIBS:
                for regime in ['complete', 'withheld_1729', 'withheld_2718', 'withheld_31415']:
                    run_marlin_one('standalone', regime, lib)
        if 'whole_library' in assays:
            for lib in LIBS:
                run_marlin_one('whole_library', 'complete', lib)

    # Score standalone + whole_library
    conc_rows, struct_rows = [], []
    for assay in ['standalone', 'whole_library']:
        for lib in LIBS:
            conc_rows += score_marlin_concentration(assay, lib)
            struct_rows += score_marlin_structure(assay, lib, 'complete')
            if assay == 'standalone':
                for s in (1729, 2718, 31415):
                    struct_rows += score_marlin_structure(assay, lib, f'withheld_{s}')

    # Merge with pre-run standalone competitor scores for side-by-side comparison
    comp_conc = pd.read_csv(COMP_SCORES / 'E2star_concentration.tsv', sep='\t')
    comp_conc.insert(0, 'assay', 'standalone')
    marlin_conc = pd.DataFrame(conc_rows)
    all_conc = pd.concat([comp_conc, marlin_conc], ignore_index=True)
    all_conc.to_csv(OUTROOT / 'E2star_concentration_all.tsv', sep='\t', index=False, float_format='%.6g')

    comp_struct = pd.read_csv(COMP_SCORES / 'structure_S_D.tsv', sep='\t')
    comp_struct.insert(0, 'assay', 'standalone')
    # Fill D f1 for competitors too
    dmask = comp_struct['endpoint'] == 'D'
    comp_struct.loc[dmask, 'f1'] = (
        2.0 * comp_struct.loc[dmask, 'tp']
        / (comp_struct.loc[dmask, 'n_novel_pred'] + comp_struct.loc[dmask, 'n_withheld'])
    )
    marlin_struct = pd.DataFrame(struct_rows)
    all_struct = pd.concat([comp_struct, marlin_struct], ignore_index=True)
    all_struct.to_csv(OUTROOT / 'structure_S_D_all.tsv', sep='\t', index=False, float_format='%.6g')

    c_rows = score_endpoint_c_concordance()
    if c_rows:
        cdf = pd.DataFrame(c_rows)
        cdf.to_csv(OUTROOT / 'concordance_C_all.tsv', sep='\t', index=False, float_format='%.6g')

    rt_rows = collect_runtime()
    if rt_rows:
        rtdf = pd.DataFrame(rt_rows)
        rtdf.to_csv(OUTROOT / 'runtime_all.tsv', sep='\t', index=False, float_format='%.6g')

    print('\n=== SUMMARY: Standalone S (Complete Full-50 F1) ===')
    s_df = all_struct[(all_struct.assay == 'standalone') & (all_struct.endpoint == 'S')]
    print(s_df.pivot(index='lib', columns='method', values='f1').round(4).to_string())

    print('\n=== SUMMARY: Standalone D (Withheld Discovery Mean F1 / P / R across 3 seeds) ===')
    d_df = all_struct[(all_struct.assay == 'standalone') & (all_struct.endpoint == 'D')]
    print(d_df.groupby(['lib', 'method'])[['precision', 'recall', 'f1']].mean().round(4).to_string())

    print('\n=== SUMMARY: Standalone E2* (Concentration Spearman / MARD) ===')
    e_df = all_conc[all_conc.assay == 'standalone']
    print(e_df.pivot(index=['lib', 'target'], columns='method', values='mard_logscale').round(4).to_string())

    if c_rows:
        print('\n=== SUMMARY: Whole-library Endpoint C (HEYA8 Cross-Protocol Human Concordance) ===')
        cdf = pd.DataFrame(c_rows)
        print(cdf.groupby('method')[['n_common', 'jaccard', 'common_mard', 'common_spearman']].mean().round(4).to_string())

    if rt_rows:
        print('\n=== SUMMARY: Whole-library Runtime (wall_seconds) ===')
        rtdf = pd.DataFrame(rt_rows)
        wl_rt = rtdf[rtdf.assay == 'whole_library']
        if len(wl_rt):
            print(wl_rt.pivot(index='lib', columns='method', values='wall_seconds').to_string())


if __name__ == '__main__':
    main()
