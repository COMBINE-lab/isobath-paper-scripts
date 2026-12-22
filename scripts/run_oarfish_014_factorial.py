#!/usr/bin/env python3
"""2x4 Factorial Quantification Benchmark: Native vs. oarfish 0.14.0.

Evaluates two held-out benchmarks:
  1) 180-gene independent simulation (high_quality_r1/r2, noisy_r1/r2):
     Catalogs: marlin_rep (R4.2), marlin_fam (R4.2), isoquant, bambu, stringtie3, oracle_truth
     Quantifiers:
       - native
       - oarfish_genome       (--genome-alignments --annotation --genome-fasta --model-coverage)
       - oarfish_genome_trunc (--genome-alignments --annotation --genome-fasta --model-truncation)
       - oarfish_tx           (--reads --annotated --seq-tech --infer-genes --model-coverage)
       - oarfish_tx_trunc     (--reads --annotated --seq-tech --infer-genes --model-truncation)
  2) SG-NEx 6 real spike-in libraries (standalone complete regime):
     Catalogs: marlin_rep (R4.2), marlin_fam (R4.2), isoquant, bambu, stringtie3, oracle_complete
     Quantifiers:
       - native
       - oarfish_genome       (--genome-alignments --annotation --genome-fasta --model-coverage [-d fw])
       - oarfish_genome_trunc (--genome-alignments --annotation --genome-fasta --model-truncation [-d fw])
       - oarfish_genome_nocov (--genome-alignments --annotation --genome-fasta [-d fw])

Outputs to: cache/revision_r4/oarfish_0_14_factorial/
"""
import collections
import csv
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from scipy.stats import spearmanr

ROOT = Path('/scratch1/txp-discovery-recomb2027')
sys.path.insert(0, str(ROOT / 'python'))
sys.path.insert(0, str(ROOT / 'scripts'))
from eval_quant import evaluate as quant_evaluate
from quant_utils import chain_key, load_method, load_transcripts, normalize, read_count_table
from revision_simulation_metrics import OFF_REGION, abundance_bootstrap, structural_panels

OARFISH = ROOT / 'env/oarfish-0.14.0/oarfish-x86_64-unknown-linux-gnu/oarfish'
SAMTOOLS = ROOT / 'env/mm/lr/bin/samtools'
REF_HUMAN = ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa'
REF_SGNEX = ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs.fa'
GTF_SGNEX_COMPLETE = ROOT / 'data/sgnex/ref/hg38_sequins_SIRV_ERCCs_longSIRVs_corrected.gtf'
PROTOCOL_PATH = ROOT / 'experiments/revision_r2/simulation_validation_protocol.json'
TRUTH_SGNEX = ROOT / 'cache/revision_r2/sgnex_assay/truth'

PREV_OUTROOT = ROOT / 'cache/revision_r4/oarfish_factorial'
OUTROOT = ROOT / 'cache/revision_r4/oarfish_0_14_factorial'
THREADS = 16
BOOTSTRAP = {'n': 2000, 'seed': 2026091207}

COMP_RC_REVCOMP = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')


def revcomp(seq: str) -> str:
    return seq.translate(COMP_RC_REVCOMP)[::-1]


def extract_tx_fasta(gtf_path: Path, fasta_path: Path, out_fa: Path):
    if out_fa.exists() and out_fa.stat().st_size > 0:
        return
    out_fa.parent.mkdir(parents=True, exist_ok=True)
    txs = load_transcripts(gtf_path)
    fa = pysam.FastaFile(str(fasta_path))
    valid_refs = set(fa.references)
    written = 0
    with out_fa.open('w') as f:
        for tid, tx in txs.items():
            if tx.chrom not in valid_refs:
                continue
            pieces = []
            for start, end in sorted(tx.exons):
                pieces.append(fa.fetch(tx.chrom, start, end))
            seq = ''.join(pieces)
            if not seq:
                continue
            if tx.strand == '-':
                seq = revcomp(seq)
            f.write(f'>{tid}\n{seq}\n')
            written += 1
    fa.close()
    if written == 0:
        raise RuntimeError(f'No transcripts extracted from {gtf_path}')


def ensure_collated_bam(src_bam: Path, dst_bam: Path, prev_bam: Path = None):
    if prev_bam is not None and prev_bam.exists() and prev_bam.stat().st_size > 0:
        return prev_bam
    if dst_bam.exists() and dst_bam.stat().st_size > 0:
        return dst_bam
    dst_bam.parent.mkdir(parents=True, exist_ok=True)
    tmp_prefix = dst_bam.parent / (dst_bam.stem + '.tmp_collate')
    cmd = [str(SAMTOOLS), 'collate', '-@', '8', '-o', str(dst_bam), str(src_bam), str(tmp_prefix)]
    subprocess.run(cmd, check=True)
    return dst_bam


def run_oarfish_genome(collated_bam: Path, gtf: Path, genome_fa: Path, out_prefix: Path, strand_filter: str = None, cov_mode: str = 'logistic'):
    quant_file = Path(str(out_prefix) + '.quant')
    if quant_file.exists() and quant_file.stat().st_size > 0:
        return quant_file
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(OARFISH),
        '--genome-alignments', str(collated_bam),
        '--annotation', str(gtf),
        '--genome-fasta', str(genome_fa),
        '--coverage-model', cov_mode,
        '-j', str(THREADS),
        '-o', str(out_prefix),
    ]
    if strand_filter:
        cmd.extend(['-d', strand_filter])
    log_path = Path(str(out_prefix) + '.log')
    t0 = time.time()
    with log_path.open('w') as log:
        res = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    if res.returncode != 0:
        tail = log_path.read_text()[-1500:]
        raise RuntimeError(f'oarfish genome ({cov_mode}) failed ({res.returncode}) on {gtf}:\n{tail}')
    print(f'  [oarfish-0.14-genome:{cov_mode}] {out_prefix.name} ({time.time()-t0:.1f}s)', flush=True)
    return quant_file


def run_oarfish_tx(reads_fq: Path, tx_fa: Path, seq_tech: str, out_prefix: Path, strand_filter: str = None, cov_mode: str = 'logistic'):
    quant_file = Path(str(out_prefix) + '.quant')
    if quant_file.exists() and quant_file.stat().st_size > 0:
        return quant_file
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(OARFISH),
        '--reads', str(reads_fq),
        '--annotated', str(tx_fa),
        '--seq-tech', seq_tech,
        '--infer-genes',
        '--coverage-model', cov_mode,
        '-j', str(THREADS),
        '-o', str(out_prefix),
    ]
    if strand_filter:
        cmd.extend(['-d', strand_filter])
    log_path = Path(str(out_prefix) + '.log')
    t0 = time.time()
    with log_path.open('w') as log:
        res = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    if res.returncode != 0:
        tail = log_path.read_text()[-1500:]
        raise RuntimeError(f'oarfish tx ({cov_mode}) failed ({res.returncode}) on {tx_fa}:\n{tail}')
    print(f'  [oarfish-0.14-tx:{cov_mode}]     {out_prefix.name} ({time.time()-t0:.1f}s)', flush=True)
    return quant_file


def load_oarfish_pooled(gtf_path: Path, quant_path: Path, include_mono: bool = False):
    txs = load_transcripts(gtf_path)
    df = pd.read_csv(quant_path, sep='\t')
    if 'tname' not in df.columns or 'num_reads' not in df.columns:
        raise ValueError(f'Unexpected oarfish columns in {quant_path}: {list(df.columns)}')
    counts = dict(zip(df['tname'].astype(str), df['num_reads'].astype(float)))
    pooled = collections.defaultdict(float)
    n_matched = 0
    for tid, tx in txs.items():
        ck = chain_key(tx, include_mono=include_mono)
        if ck is None:
            continue
        v = counts.get(tid, 0.0)
        pooled[ck] += v
        if tid in counts:
            n_matched += 1
    return {k: v for k, v in pooled.items() if v > 0.0}, n_matched, len(txs)


def load_marlin_member_multiexon(entry, include_mono=False):
    fam = load_transcripts(entry['fam_gtf'])
    ab = pd.read_csv(entry['abundance'], sep='\t', keep_default_na=False)
    ab = ab[(ab['lambda'] == 64) & (ab['prior'] == 'g0') & ab['tier'].isin(['identified', 'representative', 'member'])].copy()
    ab['assigned_read_count'] = ab['assigned_read_count'].astype(float)
    val = ab.set_index('transcript_id')['assigned_read_count']
    pooled = collections.defaultdict(float)
    for tid, tx in fam.items():
        if tid not in val.index:
            continue
        ck = chain_key(tx, include_mono=include_mono)
        if ck is None:
            continue
        pooled[ck] += float(val[tid])
    return dict(pooled)


def run_sim_r2_factorial():
    print('\n' + '=' * 72)
    print('PART 1: 180-GENE HELD-OUT SIMULATION (OARFISH 0.14.0 FACTORIAL + ORACLE)')
    print('=' * 72, flush=True)
    protocol = json.loads(PROTOCOL_PATH.read_text())
    sim_root = ROOT / protocol['output_root']
    roster = [r for r in protocol['roster'] if r.get('split') == 'validation']
    sim_out = OUTROOT / 'sim_r2'
    sim_out.mkdir(parents=True, exist_ok=True)

    all_quant = []
    all_qdiff = []

    for ds, info in protocol['datasets'].items():
        profile = info['profile']
        seq_tech = 'pac-bio-hifi' if profile == 'high_quality' else 'ont-cdna'
        source_dir = sim_root / ds
        print(f'\n--- Dataset: {ds} ({profile}, seq_tech={seq_tech}) ---', flush=True)

        coll_bam = ensure_collated_bam(
            source_dir / 'reads.bam',
            sim_out / 'collated' / f'{ds}.collated.bam',
            prev_bam=PREV_OUTROOT / 'sim_r2/collated' / f'{ds}.collated.bam',
        )

        r42_rec = json.loads((ROOT / f'cache/revision_r4/r4_2_post_unblinding/sim_r2/runs/{ds}/marlin_r4_2/run.json').read_text())
        comp_recs = {}
        for m in ['bambu', 'isoquant', 'stringtie3']:
            comp_recs[m] = json.loads((ROOT / f'cache/revision_r4/holdout_r4_1/sim_r2/runs/{ds}/{m}/run.json').read_text())

        catalogs = {
            'marlin_rep': Path(r42_rec['quant_entry']['gtf']),
            'marlin_fam': Path(r42_rec['quant_entry']['fam_gtf']),
            'isoquant': Path(comp_recs['isoquant']['quant_entry']['gtf']),
            'bambu': Path(comp_recs['bambu']['quant_entry']['gtf']),
            'stringtie3': Path(comp_recs['stringtie3']['quant_entry']['gtf']),
            'oracle_truth': source_dir / 'truth.gtf',
        }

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

        models_for_units = {
            'marlin_r4_2': load_transcripts(catalogs['marlin_rep']),
            'bambu': load_transcripts(catalogs['bambu']),
            'isoquant': load_transcripts(catalogs['isoquant']),
            'stringtie3': load_transcripts(catalogs['stringtie3']),
        }
        support_path = source_dir / 'complete_read_support.tsv'
        support = pd.read_csv(support_path, sep='\t') if support_path.exists() else pd.DataFrame(columns=['transcript', 'complete_reads'])
        _, _, _, _, chain_units = structural_panels(models_for_units, truth, annotation, metadata, roster, support)

        est_methods = {}
        est_methods['marlin_rep__native'] = load_method(r42_rec['quant_entry'], quantity='native')[0]
        est_methods['marlin_fam__native'] = load_marlin_member_multiexon(r42_rec['quant_entry'], include_mono=False)
        for m in ['isoquant', 'bambu', 'stringtie3']:
            est_methods[f'{m}__native'] = load_method(comp_recs[m]['quant_entry'], quantity='native')[0]

        ds_work = sim_out / 'runs' / ds
        reads_fq = source_dir / 'reads.fastq.gz'
        for cname, gtf_path in catalogs.items():
            q_genome = run_oarfish_genome(coll_bam, gtf_path, REF_HUMAN, ds_work / f'{cname}__oarfish_genome', cov_mode='logistic')
            est_methods[f'{cname}__oarfish_genome'] = load_oarfish_pooled(gtf_path, q_genome, include_mono=False)[0]

            q_gtrunc = run_oarfish_genome(coll_bam, gtf_path, REF_HUMAN, ds_work / f'{cname}__oarfish_genome_trunc', cov_mode='truncation')
            est_methods[f'{cname}__oarfish_genome_trunc'] = load_oarfish_pooled(gtf_path, q_gtrunc, include_mono=False)[0]

            if ds.endswith('_r1'):
                q_gnocov = run_oarfish_genome(coll_bam, gtf_path, REF_HUMAN, ds_work / f'{cname}__oarfish_genome_nocov', cov_mode='none')
                est_methods[f'{cname}__oarfish_genome_nocov'] = load_oarfish_pooled(gtf_path, q_gnocov, include_mono=False)[0]

            tx_fa = PREV_OUTROOT / 'sim_r2/runs' / ds / 'tx_fa' / f'{cname}.fa'
            if not tx_fa.exists():
                tx_fa = ds_work / 'tx_fa' / f'{cname}.fa'
                extract_tx_fasta(gtf_path, REF_HUMAN, tx_fa)

            q_tx = run_oarfish_tx(reads_fq, tx_fa, seq_tech, ds_work / f'{cname}__oarfish_tx', cov_mode='logistic')
            est_methods[f'{cname}__oarfish_tx'] = load_oarfish_pooled(gtf_path, q_tx, include_mono=False)[0]

            q_tx_trunc = run_oarfish_tx(reads_fq, tx_fa, seq_tech, ds_work / f'{cname}__oarfish_tx_trunc', cov_mode='truncation')
            est_methods[f'{cname}__oarfish_tx_trunc'] = load_oarfish_pooled(gtf_path, q_tx_trunc, include_mono=False)[0]

        for vals in est_methods.values():
            for c in vals:
                if c not in chain_units:
                    chain_units[c] = OFF_REGION

        fixed_common = set(truth_counts).intersection(*(set(est_methods[f'{m}__native']) for m in ['bambu', 'isoquant', 'stringtie3']))
        qdf = quant_evaluate(truth_counts, est_methods, fixed_common)
        qdf.insert(0, 'dataset', ds)
        qdf.insert(1, 'profile', profile)
        all_quant.append(qdf)

        boot_keys = [
            'marlin_fam__native', 'marlin_rep__native',
            'marlin_fam__oarfish_genome', 'marlin_rep__oarfish_genome',
            'marlin_fam__oarfish_genome_trunc', 'marlin_rep__oarfish_genome_trunc',
            'isoquant__native', 'isoquant__oarfish_genome', 'isoquant__oarfish_genome_trunc',
            'bambu__native', 'bambu__oarfish_genome', 'bambu__oarfish_genome_trunc',
            'stringtie3__native', 'stringtie3__oarfish_genome', 'stringtie3__oarfish_genome_trunc',
            'oracle_truth__oarfish_genome', 'oracle_truth__oarfish_genome_trunc',
        ]
        boot_est = {k: est_methods[k] for k in boot_keys}
        qci, qdiff = abundance_bootstrap(truth_counts, boot_est, chain_units, roster, fixed_common, **BOOTSTRAP)
        qdiff.insert(0, 'dataset', ds)
        qdiff.insert(1, 'profile', profile)
        all_qdiff.append(qdiff)

    qall = pd.concat(all_quant, ignore_index=True)
    qall.to_csv(sim_out / 'quant_factorial_all.tsv', sep='\t', index=False, float_format='%.6g')
    qdall = pd.concat(all_qdiff, ignore_index=True)
    qdall.to_csv(sim_out / 'quant_factorial_diff_ci.tsv', sep='\t', index=False, float_format='%.6g')

    for view in ['global_expressed', 'global_union', 'fixed_common']:
        sub = qall[qall.view == view].copy()
        if sub.empty:
            continue
        sub[['catalog', 'quantifier']] = sub['method'].str.split('__', expand=True)
        print(f'\n=== 180-GENE SIM (Oarfish 0.14.0): {view} — MEAN MARD (by profile) ===')
        piv = sub.groupby(['profile', 'catalog', 'quantifier'])['mard'].mean().unstack('quantifier')
        print(piv.round(4).to_string())
        print(f'\n=== 180-GENE SIM (Oarfish 0.14.0): {view} — MEAN SPEARMAN (by profile) ===')
        piv_s = sub.groupby(['profile', 'catalog', 'quantifier'])['spearman'].mean().unstack('quantifier')
        print(piv_s.round(4).to_string())


LIBS = {
    'HEYA8_cDNA': ('SGNex_HEYA8_cDNA_replicate1_run4', False),
    'HEYA8_directcDNA': ('SGNex_HEYA8_directcDNA_replicate1_run3', False),
    'HEYA8_directRNA': ('SGNex_HEYA8_directRNA_replicate1_run1', True),
    'HEYA8_PacBio': ('SGNex_HEYA8_PacBio-SMRTcell_replicate4_run1', False),
    'H9_cDNA': ('SGNex_H9_cDNA_replicate2_run4', False),
    'H9_directcDNA': ('SGNex_H9_directcDNA_replicate2_run3', False),
}
SIRV_RANGE = (1001, 228019)
LONGSIRV_RANGE = (230020, 363957)
ERCC_RANGE = (364958, 537365)
SIRV_TRUTH = {l: ('sirv_e2.tsv', 'e2_molarity_rel') for l in ['HEYA8_cDNA', 'HEYA8_directcDNA', 'HEYA8_directRNA']}
SIRV_TRUTH.update({l: ('sirv_e0.tsv', 'e0_molarity_amol_ul') for l in ['HEYA8_PacBio', 'H9_cDNA', 'H9_directcDNA']})
HAS_SEQUIN = {'HEYA8_cDNA', 'HEYA8_directcDNA', 'HEYA8_directRNA', 'HEYA8_PacBio'}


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
    for r in csv.DictReader(open(TRUTH_SGNEX / fname), delimiter='\t'):
        v = r.get(col, '')
        rows[r['transcript_id']] = (r.get('intron_chain', ''), float(v) if v not in ('', None) else None)
    return rows


def conc_metrics(est, tru, equimolar=False):
    est = np.asarray(est, float)
    tru = np.asarray(tru, float)
    det = est > 0
    out = dict(n=len(est), n_detected=int(det.sum()), frac_detected=float(det.mean()) if len(est) else np.nan)
    if det.sum() < 2:
        return {**out, 'spearman': np.nan, 'mard_logscale': np.nan, 'pair_logfold_median': np.nan, 'cv': np.nan}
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


def make_spikein_oracle_gtf(out_gtf: Path):
    if out_gtf.exists() and out_gtf.stat().st_size > 0:
        return
    out_gtf.parent.mkdir(parents=True, exist_ok=True)
    with GTF_SGNEX_COMPLETE.open() as fin, out_gtf.open('w') as fout:
        for line in fin:
            if line.startswith('#'):
                continue
            chrom = line.split('\t', 1)[0]
            if chrom in ('chrIS', 'SIRVomeERCCome'):
                fout.write(line)


def run_sgnex_factorial():
    print('\n' + '=' * 72)
    print('PART 2: SG-NEx 6 REAL SPIKE-IN LIBRARIES (OARFISH 0.14.0 FACTORIAL + ORACLE)')
    print('=' * 72, flush=True)
    sg_out = OUTROOT / 'sgnex'
    sg_out.mkdir(parents=True, exist_ok=True)

    oracle_gtf = PREV_OUTROOT / 'sgnex/oracle_spikein_complete.gtf'
    if not oracle_gtf.exists():
        oracle_gtf = sg_out / 'oracle_spikein_complete.gtf'
        make_spikein_oracle_gtf(oracle_gtf)

    sirv_truth = load_transcripts(TRUTH_SGNEX / 'sirv_structure.gtf')
    sirv_mult = collections.Counter(chain_key(t, include_mono=True) for t in sirv_truth.values())
    comp = load_transcripts(oracle_gtf)
    seq = {t: v for t, v in comp.items() if v.chrom == 'chrIS'}
    sconc = load_truth_conc('sequin_mixA_v2.tsv', 'mixA_v2_conc')
    seq_mult = collections.Counter(chain_key(t, include_mono=True) for t in seq.values())

    rows = []
    for lib, (ds, forward_only) in LIBS.items():
        print(f'\n--- SG-NEx Library: {lib} (forward_only={forward_only}) ---', flush=True)
        src_bam = ROOT / f'cache/revision_r2/sgnex_assay/standalone_bam/{ds}.spikein.bam'
        coll_bam = ensure_collated_bam(
            src_bam,
            sg_out / 'collated' / f'{lib}.spikein.collated.bam',
            prev_bam=PREV_OUTROOT / 'sgnex/collated' / f'{lib}.spikein.collated.bam',
        )

        r42_rec = json.loads((ROOT / f'cache/revision_r4/r4_2_post_unblinding/sgnex/runs/standalone/complete/{lib}/marlin_r4_2/run.json').read_text())
        comp_recs = {}
        for m in ['bambu', 'isoquant', 'stringtie3']:
            comp_recs[m] = json.loads((ROOT / f'experiments/revision_r2/sgnex/competitor_runs/standalone/complete/{lib}/{m}/run.json').read_text())

        catalogs = {
            'marlin_rep': Path(r42_rec['quant_entry']['gtf']),
            'marlin_fam': Path(r42_rec['quant_entry']['fam_gtf']),
            'isoquant': Path(comp_recs['isoquant']['quant_entry']['gtf']),
            'bambu': Path(comp_recs['bambu']['quant_entry']['gtf']),
            'stringtie3': Path(comp_recs['stringtie3']['quant_entry']['gtf']),
            'oracle_complete': oracle_gtf,
        }

        est_views = {}
        est_views[('marlin_rep', 'native')] = load_method(r42_rec['quant_entry'], include_mono=True, quantity='native')[0]
        est_views[('marlin_fam', 'native')] = load_marlin_member_multiexon(r42_rec['quant_entry'], include_mono=True)
        for m in ['isoquant', 'bambu', 'stringtie3']:
            est_views[(m, 'native')] = load_method(comp_recs[m]['quant_entry'], include_mono=True, quantity='native')[0]

        lib_work = sg_out / 'runs' / lib
        strand_arg = 'fw' if forward_only else None
        for cname, gtf_path in catalogs.items():
            q_g = run_oarfish_genome(coll_bam, gtf_path, REF_SGNEX, lib_work / f'{cname}__oarfish_genome', strand_filter=strand_arg, cov_mode='logistic')
            est_views[(cname, 'oarfish_genome')] = load_oarfish_pooled(gtf_path, q_g, include_mono=True)[0]

            q_gt = run_oarfish_genome(coll_bam, gtf_path, REF_SGNEX, lib_work / f'{cname}__oarfish_genome_trunc', strand_filter=strand_arg, cov_mode='truncation')
            est_views[(cname, 'oarfish_genome_trunc')] = load_oarfish_pooled(gtf_path, q_gt, include_mono=True)[0]

            q_gn = run_oarfish_genome(coll_bam, gtf_path, REF_SGNEX, lib_work / f'{cname}__oarfish_genome_nocov', strand_filter=strand_arg, cov_mode='none')
            est_views[(cname, 'oarfish_genome_nocov')] = load_oarfish_pooled(gtf_path, q_gn, include_mono=True)[0]

        fname, col = SIRV_TRUTH[lib]
        equimolar = 'e0' in fname
        sirv_conc = load_truth_conc(fname, col)

        for (cname, qname), pooled in est_views.items():
            spike = {k: v for k, v in pooled.items()
                     if spikein_class(k[0], k[2][1] if k[2][0] == 'mono' else k[2][0][0]) is not None}
            cpm = normalize(spike)
            est, tru = [], []
            for tid, t in sirv_truth.items():
                ck = chain_key(t, include_mono=True)
                est.append(cpm.get(ck, 0.0) / sirv_mult[ck])
                tru.append(sirv_conc[tid][1])
            m = conc_metrics(est, tru, equimolar=equimolar)
            rows.append(dict(lib=lib, target='SIRV_' + ('E0' if equimolar else 'E2'),
                             catalog=cname, quantifier=qname, **m))
            if lib in HAS_SEQUIN:
                est2, tru2 = [], []
                for tid, t in seq.items():
                    if sconc.get(tid, (None, None))[1] is None:
                        continue
                    ck = chain_key(t, include_mono=True)
                    est2.append(cpm.get(ck, 0.0) / seq_mult[ck])
                    tru2.append(sconc[tid][1])
                m2 = conc_metrics(est2, tru2, equimolar=False)
                rows.append(dict(lib=lib, target='Sequin_MixA_v2',
                                 catalog=cname, quantifier=qname, **m2))

    df = pd.DataFrame(rows)
    df.to_csv(sg_out / 'sgnex_factorial_all.tsv', sep='\t', index=False, float_format='%.6g')

    print('\n=== SG-NEx (Oarfish 0.14.0) 7 non-equimolar targets: MEAN SPEARMAN ===')
    ne = df[df.target != 'SIRV_E0']
    print(ne.groupby(['catalog', 'quantifier'])['spearman'].mean().unstack('quantifier').round(4).to_string())

    print('\n=== SG-NEx (Oarfish 0.14.0) all 10 targets: MEAN LOG-SCALE MARD ===')
    print(df.groupby(['catalog', 'quantifier'])['mard_logscale'].mean().unstack('quantifier').round(4).to_string())

    print('\n=== SG-NEx (Oarfish 0.14.0) Equimolar SIRV_E0: MEAN CV ===')
    eq = df[df.target == 'SIRV_E0']
    print(eq.groupby(['catalog', 'quantifier'])['cv'].mean().unstack('quantifier').round(4).to_string())


if __name__ == '__main__':
    run_sim_r2_factorial()
    run_sgnex_factorial()
