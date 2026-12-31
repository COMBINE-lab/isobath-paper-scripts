#!/usr/bin/env python3
"""v0.4.0 stress and refresh benchmark suite:
  1. Simulated cross-species reference-guided benchmarks (fly, zebrafish, mouse; >=1 and >=5 reads)
  2. Realistic truncated ONT chr1-8 (phased DP, witnessed-chain, and 100%/50%/15%/3% GTF sparsity)
  3. Contemporary 3-platform human UHRR guided + TUSCO-novel + orthogonal & replicate reproducibility
  4. Real experimental mouse (3 platforms x default and in-sample self-withholding)
  5. Real human K562 chromatin-associated nascent direct RNA (nano-COP SRR15529844)
"""
from __future__ import annotations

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
import pysam

ROOT = Path(os.environ.get('TXP_ROOT', '/scratch1/txp-discovery-recomb2027'))
ISOBATH = Path(os.environ.get('ISOBATH_BIN', '/scratch1/isobath/target/release/isobath'))
PY = Path(os.environ.get('PYTHON_BIN', str(ROOT / 'env/mm/lr/bin/python')))
OUT_DIR = Path(os.environ.get('OUT_DIR', str(ROOT / 'cache/v05_benchmarks')))
OUT_DIR.mkdir(parents=True, exist_ok=True)
CS = ROOT / 'cache/revision_r4/cross_species'
PD = ROOT / 'cache/revision_r3/phase_diagram'
GENOME = ROOT / 'data/refs/GRCh38.primary_assembly.genome.fa'
ANN_HUMAN = ROOT / 'data/wtc11/annotation.gtf'
POLYA_BED = ROOT / 'data/wtc11/orthogonal/polya_sites.bed'
NANOCOP_BAM = ROOT / 'cache/premrna_eval/SRR15529844.grch38.bam'
TMP = Path(os.environ.get('TMP_DIR', '/scratch1/txp-discovery-recomb2027/cache/v05_tmp/stress_refresh'))
THREADS = int(os.environ.get('THREADS', '16'))

if TMP.exists():
    shutil.rmtree(TMP)
TMP.mkdir(parents=True)

sys.path.insert(0, str(ROOT / 'python'))
sys.path.insert(0, str(ROOT / 'scripts'))
from quant_utils import chain_key, load_transcripts
from run_tusco_uhrr import TUSCO_DIR, evaluate_tusco, load_gtf_transcripts, load_tusco_genes

CANON_FWD = {('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')}
CANON_REV = {('CT', 'AC'), ('CT', 'GC'), ('GT', 'AT')}


def run_cmd(cmd: list[str]) -> float:
    t0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True)
    dt = round(time.perf_counter() - t0, 1)
    if res.returncode != 0:
        raise RuntimeError(f"failed: {' '.join(cmd)}\n{res.stderr[-1500:]}")
    return dt


def run_iso(bam: Path, ref: Path, gtf: Path | None, preset: str, od: Path, extra: list[str] | None = None):
    if od.exists():
        shutil.rmtree(od)
    cmd = [str(ISOBATH), 'assemble', '-b', str(bam), '-r', str(ref), '-p', preset, '-o', str(od), '-t', str(THREADS), '--force']
    if gtf is not None:
        cmd += ['-g', str(gtf)]
    if extra:
        cmd += extra
    return od, run_cmd(cmd)


def eval_gtf(truth: Path, pred: Path, annot: Path | None, out_tsv: Path):
    cmd = [str(PY), str(ROOT / 'python/eval_gtf.py'), '--truth', str(truth), '--pred', f'm={pred}', '--out', str(out_tsv)]
    if annot is not None:
        cmd += ['--annotation', str(annot)]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    return pd.read_csv(out_tsv, sep='\t').set_index('metric')


def load_polya(bed_path: Path):
    by_cs = collections.defaultdict(list)
    with open(bed_path) as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 6:
                continue
            by_cs[(p[0], p[5])].append((int(p[1]) + int(p[2])) // 2)
    return {k: np.array(sorted(v), dtype=np.int64) for k, v in by_cs.items()}


def uhrr_ortho(gtf_path: Path, ann_ics: set, ann_juncs: set, polya: dict, fa: pysam.FastaFile):
    txs = load_gtf_transcripts(gtf_path)
    ann_me = nov_me = mono = ann_pa = nov_pa = nov_j = nov_can = dn_me = dn_j = dn_can = 0
    nov_chains = set()
    for tid, rec in txs.items():
        if not rec['introns']:
            mono += 1
            continue
        ck = (rec['chrom'], rec['strand'], rec['introns'])
        end3 = rec['exons'][-1][1] if rec['strand'] == '+' else rec['exons'][0][0]
        arr = polya.get((rec['chrom'], rec['strand']))
        pa = False
        if arr is not None and len(arr):
            idx = int(np.searchsorted(arr, end3))
            d = 10**9
            if idx < len(arr):
                d = min(d, abs(int(arr[idx]) - end3))
            if idx > 0:
                d = min(d, abs(int(arr[idx - 1]) - end3))
            pa = (d <= 50)
        if ck in ann_ics:
            ann_me += 1
            ann_pa += int(pa)
        else:
            nov_me += 1
            nov_pa += int(pa)
            nov_chains.add(ck)
            is_dn = str(rec.get('gid', '')).startswith('NL') or str(tid).startswith('NL')
            if is_dn:
                dn_me += 1
            for d, a in rec['introns']:
                is_can = False
                try:
                    pair = (fa.fetch(rec['chrom'], d - 1, d + 1).upper(), fa.fetch(rec['chrom'], a - 2, a).upper())
                    is_can = (rec['strand'] == '+' and pair in CANON_FWD) or (rec['strand'] == '-' and pair in CANON_REV)
                except Exception:
                    pass
                if (rec['chrom'], rec['strand'], d, a) not in ann_juncs:
                    nov_j += 1
                    nov_can += int(is_can)
                if is_dn:
                    dn_j += 1
                    dn_can += int(is_can)
    return {
        'ann_me': ann_me, 'ann_polya': round(ann_pa / ann_me, 4) if ann_me else 0.0,
        'nov_me': nov_me, 'nov_polya': round(nov_pa / nov_me, 4) if nov_me else 0.0,
        'nov_canon': round(nov_can / nov_j, 4) if nov_j else 0.0,
        'dn_me': dn_me, 'dn_canon': round(dn_can / dn_j, 3) if dn_j else 0.0, 'mono': mono,
    }, nov_chains


def thin_gtf(src: Path, dst: Path, mode: str):
    lines = src.read_text().splitlines()
    if mode == '3pct':
        genes_seen, gset = [], set()
        for l in lines:
            if l.startswith('#') or '\t' not in l:
                continue
            for tok in l.split('\t')[8].split(';'):
                tok = tok.strip()
                if tok.startswith('gene_id '):
                    g = tok.split('"')[1]
                    if g not in gset:
                        gset.add(g)
                        genes_seen.append(g)
        keep = set(genes_seen[:max(1, int(len(genes_seen) * 0.03))])
        with open(dst, 'w') as fh:
            for l in lines:
                if l.startswith('#'):
                    continue
                for tok in l.split('\t')[8].split(';'):
                    tok = tok.strip()
                    if tok.startswith('gene_id '):
                        if tok.split('"')[1] in keep:
                            fh.write(l + '\n')
                        break
    else:
        chroms = {'chr1', 'chr2', 'chr3', 'chr4'} if mode == '50pct' else {'chr1'}
        with open(dst, 'w') as fh:
            for l in lines:
                if not l.startswith('#') and l.split('\t')[0] in chroms:
                    fh.write(l + '\n')


def main():
    out = {'cross_species_sim': {}, 't1': {}, 'uhrr': {}, 'uhrr_repro': {}, 'mouse_real': {}, 'nanocop': {}}
    polya = load_polya(POLYA_BED)
    fa = pysam.FastaFile(str(GENOME))
    ann_all = load_gtf_transcripts(ANN_HUMAN)
    ann_ics = {(r['chrom'], r['strand'], r['introns']) for r in ann_all.values() if r['introns']}
    ann_juncs = {(r['chrom'], r['strand'], d, a) for r in ann_all.values() for d, a in r['introns']}

    print("=== 1. CROSS-SPECIES SIMULATED GUIDED (held80, ge1 & ge5) ===", flush=True)
    for sp in ('fly', 'zebrafish', 'mouse'):
        for tech, preset in [('hifi', 'pacbio'), ('ns_cdna', 'ont')]:
            key = f'{sp}.{tech}'
            od, dt = run_iso(CS / f'bams/{key}.bam', CS / f'ref/{sp}/genome.fa', CS / f'ref/{sp}/held80.gtf', preset, TMP / f'cs_{sp}_{tech}')
            d1 = eval_gtf(CS / f'truth/{key}.truth_ge1.gtf', od / 'assembly.gtf', CS / f'ref/{sp}/held80.gtf', TMP / f'cs_{sp}_{tech}_1.tsv')
            d5 = eval_gtf(CS / f'truth/{key}.truth_ge5.gtf', od / 'assembly.gtf', CS / f'ref/{sp}/held80.gtf', TMP / f'cs_{sp}_{tech}_5.tsv')
            out['cross_species_sim'][key] = {
                'f50': round(float(d1.loc['full', 'f1']), 4),
                'ic': round(float(d1.loc['distinct_intron_chain', 'f1']), 4),
                'ge5': round(float(d5.loc['full', 'f1']), 4),
                's': dt,
            }
            r = out['cross_species_sim'][key]
            print(f"  [{key:18s}] Full-50={r['f50']:.4f} IC={r['ic']:.4f} ge5={r['ge5']:.4f} ({dt}s)", flush=True)

    print("\n=== 2. T1_REALONT (phased DP, witnessed-chain, 50/15/3% GTF sparsity) ===", flush=True)
    t1_bam = PD / 'reads/T1_realont.bam'
    t1_masked = ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/w25_jemp_chr1-8.gtf'
    t1_truth = ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/truth_chr1-8.gtf'
    gtf_50 = TMP / 't1_50pct.gtf'; thin_gtf(t1_masked, gtf_50, '50pct')
    gtf_15 = TMP / 't1_15pct.gtf'; thin_gtf(t1_masked, gtf_15, '15pct')
    gtf_3 = TMP / 't1_3pct.gtf'; thin_gtf(t1_masked, gtf_3, '3pct')
    for lbl, g in [('full_100pct', t1_masked), ('chr1_4_50pct', gtf_50), ('chr1_15pct', gtf_15), ('sub_3pct', gtf_3)]:
        od, dt = run_iso(t1_bam, GENOME, g, 'ont', TMP / f't1_{lbl}')
        d1 = eval_gtf(t1_truth, od / 'assembly.gtf', t1_masked, TMP / f't1_{lbl}.tsv')
        r = {
            'f50': round(float(d1.loc['full', 'f1']), 4), 'f50_p': round(float(d1.loc['full', 'precision']), 4),
            'f50_r': round(float(d1.loc['full', 'recall']), 4),
            'ic': round(float(d1.loc['distinct_intron_chain', 'f1']), 4),
            'ic_p': round(float(d1.loc['distinct_intron_chain', 'precision']), 4),
            'ic_r': round(float(d1.loc['distinct_intron_chain', 'recall']), 4),
            'nov_p': round(float(d1.loc['intron_chain', 'prec_novel']), 4), 's': dt,
        }
        out['t1'][lbl] = r
        print(f"  [T1 {lbl:13s}] F50={r['f50']:.4f} IC={r['ic']:.4f} novP={r['nov_p']:.4f} ({dt}s)", flush=True)

    wc_dir = TMP / 't1_wc'; wc_dir.mkdir()
    wc_loci = wc_dir / 't1.loci.jsonl.gz'
    dt_b = run_cmd([str(ISOBATH), 'build-loci', '-t', str(THREADS), '--force', '--bam', str(t1_bam), '--genome', str(GENOME), '--gtf', str(t1_masked), '--out', str(wc_loci), '--stats', str(wc_dir / 's.tsv'), '--end-overhang-tol', '20', '--junction-correction-tol', '10', '--junction-correction-ratio', '5', '--annot-snap-tol', '0', '--end-anchor', 'bayes', '--seq-meta', 'true', '--mend-junctions', 'true', '--splice-cal', 'true', '--rescue-tails', 'true', '--novel-terminal-end-fallback', 'true', '--novel-locus-min-mapq-frac', '0.5', '--check-unspliced-beyond', 'true', '--discover-novel-loci', 'true', '--min-novel-locus-reads', '2'])
    dt_s = run_cmd([str(ISOBATH), 'solve-loci', '-t', str(THREADS), '--force', '--loci', str(wc_loci), '--out', str(wc_dir / 'assembly'), '--lambda', '64', '--cell-jitter-alpha', '0.4', '--over-cap-lambda-scale', '4', '--annotated-delta-scale', '0.5', '--annotated-unique-read', 'true', '--refine-ends', 'false', '--intervals', 'false', '--pas-priors', 'true', '--pre-mrna-model', 'true', '--end-ratio-max-calibrated', '100', '--unannotated-locus-mode', 'auto', '--clean-names', 'true', '--end-anchor', 'bayes', '--bayes-target', 'adaptive', '--phase-junction-pairs', 'true', '--catalog-tier', 'off', '--candidates', 'observed-chain', '--novel-prior', 'embedded-r4'])
    d1 = eval_gtf(t1_truth, wc_dir / 'assembly.gtf', t1_masked, TMP / 't1_wc.tsv')
    out['t1']['witnessed_chain'] = {'f50': round(float(d1.loc['full', 'f1']), 4), 'f50_p': round(float(d1.loc['full', 'precision']), 4), 'f50_r': round(float(d1.loc['full', 'recall']), 4), 'ic': round(float(d1.loc['distinct_intron_chain', 'f1']), 4), 's': round(dt_b + dt_s, 1)}

    print("\n=== 3. UHRR GUIDED & TUSCO-NOVEL ===", flush=True)
    tgenes = load_tusco_genes()
    ann_tusco = load_gtf_transcripts(TUSCO_DIR / 'annotation_tusco_regions_guided.gtf')
    tusco_ref = {tid: rec for tid, rec in ann_tusco.items() if rec['gid'] in tgenes}
    masked_tusco = TUSCO_DIR / 'annotation_minus_tusco.gtf'
    uch = {}
    for name, bam, guide, preset, do_o in [
        ('ont_r10_rep1_guided',   ROOT / 'data/modern_uhrr/ont_r10_cdna/uhrr_cdna_rep1.bam', ANN_HUMAN, 'ont', True),
        ('ont_r10_rep2_guided',   ROOT / 'data/modern_uhrr/ont_r10_cdna/uhrr_cdna_rep2.bam', ANN_HUMAN, 'ont', True),
        ('ont_rna004_guided',     ROOT / 'data/modern_uhrr/ont_rna004/uhrr_rna004_rep1.bam', ANN_HUMAN, 'ont-drna', True),
        ('pb_kinnex_rep1_guided', ROOT / 'data/modern_uhrr/pb_kinnex/uhrr_kinnex_rep1.aln.bam', ANN_HUMAN, 'pacbio', True),
        ('pb_kinnex_rep2_guided', ROOT / 'data/modern_uhrr/pb_kinnex/uhrr_kinnex_rep2.aln.bam', ANN_HUMAN, 'pacbio', True),
        ('ont_r10_tusconov',      ROOT / 'data/modern_uhrr/ont_r10_cdna/uhrr_cdna_rep1.bam', masked_tusco, 'ont', False),
        ('ont_rna004_tusconov',   ROOT / 'data/modern_uhrr/ont_rna004/uhrr_rna004_rep1.bam', masked_tusco, 'ont-drna', False),
        ('pb_kinnex_tusconov',    ROOT / 'data/modern_uhrr/pb_kinnex/uhrr_kinnex_rep1.aln.bam', masked_tusco, 'pacbio', False),
    ]:
        od, dt = run_iso(bam, GENOME, guide, preset, TMP / f'uhrr_{name}')
        ea = evaluate_tusco(od / 'assembly.gtf', tusco_ref, subset='all')
        em = evaluate_tusco(od / 'assembly.gtf', tusco_ref, subset='multi')
        rec = {'all': ea, 'multi': em, 's': dt}
        if do_o:
            o, nc = uhrr_ortho(od / 'assembly.gtf', ann_ics, ann_juncs, polya, fa)
            rec['ortho'] = o
            uch[name] = nc
        out['uhrr'][name] = rec
        print(f"  [UHRR {name:21s}] All={ea['nrF1']:5.2f}% ME={em['nrF1']:5.2f}% ({dt}s)", flush=True)

    jacc = lambda a, b: round(len(a & b) / len(a | b), 4) if (a | b) else 0.0
    out['uhrr_repro'] = {
        'r10_rep1_2': jacc(uch['ont_r10_rep1_guided'], uch['ont_r10_rep2_guided']),
        'pb_rep1_2': jacc(uch['pb_kinnex_rep1_guided'], uch['pb_kinnex_rep2_guided']),
        'r10_in_rna': round(len(uch['ont_r10_rep1_guided'] & uch['ont_rna004_guided']) / len(uch['ont_r10_rep1_guided']), 4),
        'rna_in_r10': round(len(uch['ont_r10_rep1_guided'] & uch['ont_rna004_guided']) / len(uch['ont_rna004_guided']), 4),
    }

    print("\n=== 4. REAL MOUSE (DEFAULT & SELF-WITHHOLDING) ===", flush=True)
    comp_ics = {chain_key(tx) for tx in load_transcripts(CS / 'ref/mouse/annotation.gtf').values() if chain_key(tx) is not None}
    held_ics = {chain_key(tx) for tx in load_transcripts(CS / 'ref/mouse/held80.gtf').values() if chain_key(tx) is not None}
    wh_ics = comp_ics - held_ics
    for lib, preset in [('mouse.pacbio_flnc', 'pacbio'), ('mouse.cdna_r10', 'ont'), ('mouse.drna004', 'ont-drna')]:
        out['mouse_real'][lib] = {}
        for mode, ex in [('default', []), ('self', ['--novel-prior', 'self'])]:
            od, dt = run_iso(CS / f'bams/{lib}.bam', CS / 'ref/mouse/genome.fa', CS / 'ref/mouse/held80.gtf', preset, TMP / f'{lib}_{mode}', ex)
            pics = {chain_key(tx) for tx in load_transcripts(od / 'assembly.gtf').values() if chain_key(tx) is not None}
            fsm = round(100.0 * len(pics & comp_ics) / len(pics), 1)
            nov = pics - held_ics
            wh = len(nov & wh_ics)
            wp = round(100.0 * wh / len(nov), 1) if nov else 0.0
            out['mouse_real'][lib][mode] = {'s': dt, 'me': len(pics), 'fsm': fsm, 'wh': wh, 'wp': wp}
            print(f"  [mouse] {lib:18s} {mode:8s} {dt:5.1f}s | ME={len(pics):5d} FSM={fsm:.1f}% wh={wh:4d} ({wp:.1f}%)", flush=True)

    (OUT_DIR / 'v050_refresh_results.json').write_text(json.dumps(out, indent=2))
    shutil.rmtree(TMP, ignore_errors=True)
    print("\nDone.", flush=True)


if __name__ == '__main__':
    main()
