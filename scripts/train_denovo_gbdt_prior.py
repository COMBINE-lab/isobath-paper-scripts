#!/usr/bin/env python3
"""Train a 20-feature, 100% annotation-free, species-size-invariant, poly(A)-invariant
pure-Rust GBDT NovelPriorModel for de novo assembly (`embedded-denovo`).

Trained STRICTLY on human dev de novo candidates (pb_chr1 + t1_realont chr1-8).
Zero cross-species data, zero 180-gene holdout data, zero UHRR data enter training.
No min_prob hard-kill (min_prob=0.0): bounded log-odds softly penalize truncated
intron sub-chains, non-canonical slips, and internal priming while preserving true
low-depth (2-4 read) genes across all species and protocols.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score, average_precision_score

ROOT = Path('/scratch1/txp-discovery-recomb2027')
sys.path.insert(0, str(ROOT / 'scripts'))
from train_gbdt_prior_multi import load_chains_from_gtf, exons_str_to_chain, export_hgb_to_marlin_json

FEATURES_DENOVO = [
    'n_compatible', 'n_unique', 'frac_locus_reads', 'full_chain_reads', 'exact_chain_reads',
    'min_jxn_support', 'sup5', 'sup3', 'mad5', 'mad3', 'locus_depth',
    'canon_all', 'n_noncanon', 'genomic_a_frac_3p', 'max_a_run_3p', 'min_adj_jxn_phasing',
    'lib_p5_hat', 'lib_p3_hat', 'is_ic_subchain_pool', 'ic_subchain_max_ext',
]


def load_labeled(cand_tsv: Path, truth_gtf: Path, tag: str) -> pd.DataFrame:
    truth_chains = load_chains_from_gtf(truth_gtf)
    df = pd.read_csv(cand_tsv, sep='\t', low_memory=False)
    df = df[df['is_multiexon'] == 1].copy()
    # Label by exact multi-exon intron chain match against truth
    chains = [exons_str_to_chain(c, s, e) for c, s, e in zip(df['chrom'], df['strand'], df['exons'])]
    df['y'] = [1 if (ck is not None and ck in truth_chains) else 0 for ck in chains]
    df['source'] = tag
    # Deduplicate candidate table to one row per (locus, intron_chain) keeping highest exact_chain_reads/n_compatible
    df['ic_key'] = [str(ck) for ck in chains]
    df = df.sort_values(['exact_chain_reads', 'n_compatible'], ascending=False).drop_duplicates(['locus', 'ic_key'])
    print(f'[{tag}] multi-exon unique-chain candidates: {len(df):7d} (pos={df["y"].sum():6d}, rate={df["y"].mean():.4f})', flush=True)
    return df


def main():
    out_dir = ROOT / 'cache/revision_r4/r4_3_denovo_dev/denovo_prior'
    out_dir.mkdir(parents=True, exist_ok=True)

    df_pb = load_labeled(
        ROOT / 'cache/revision_r4/r4_3_denovo_dev/pb_chr1_v5/emit_cand.candidates.tsv',
        ROOT / 'cache/revision_r4/r4_3_denovo_dev/pb_chr1/truth_chr1.gtf',
        'pb_chr1',
    )
    df_ont = load_labeled(
        ROOT / 'cache/revision_r4/r4_3_denovo_dev/t1_realont_v5/emit_cand.candidates.tsv',
        ROOT / 'cache/revision_r4/ws5/t1_realont_w25_jemp/truth_chr1-8.gtf',
        't1_realont',
    )

    df = pd.concat([df_pb, df_ont], ignore_index=True)
    X = df[FEATURES_DENOVO].apply(pd.to_numeric, errors='coerce').to_numpy(dtype=np.float64)
    y = df['y'].to_numpy(dtype=np.int32)

    # Equal total weight between PacBio and ONT dev sets so neither platform dominates
    w = np.ones(len(df), dtype=np.float64)
    is_pb = (df['source'] == 'pb_chr1').to_numpy()
    w[is_pb] = len(df_ont) / max(1, len(df_pb))

    # OOCV check: train on odd chroms of t1_realont + pb_chr1, eval on even chroms of t1_realont
    is_even = df['chrom'].isin(['chr2', 'chr4', 'chr6', 'chr8']).to_numpy()
    clf_cv = HistGradientBoostingClassifier(
        max_iter=100, max_depth=5, max_leaf_nodes=24, min_samples_leaf=50,
        learning_rate=0.06, l2_regularization=2.0, random_state=42,
    )
    clf_cv.fit(X[~is_even], y[~is_even], sample_weight=w[~is_even])
    p_even = clf_cv.predict_proba(X[is_even])[:, 1]
    print(f'[OOCV even chroms t1_realont] AUROC={roc_auc_score(y[is_even], p_even):.4f} AUPRC={average_precision_score(y[is_even], p_even):.4f}', flush=True)

    # Train full human-dev model
    clf = HistGradientBoostingClassifier(
        max_iter=100, max_depth=5, max_leaf_nodes=24, min_samples_leaf=50,
        learning_rate=0.06, l2_regularization=2.0, random_state=42,
    )
    clf.fit(X, y, sample_weight=w)

    # Export soft-bounded models at scales 8, 12, 16 (min_prob=0.0, NEVER hard-killing!)
    for scale in [8.0, 12.0, 16.0]:
        model = export_hgb_to_marlin_json(
            clf, FEATURES_DENOVO, scale=scale, lo=-60.0, hi=15.0,
            c_min=1.0, c_max=1000.0,
            meta={
                'name': f'marlin_denovo_gbdt_s{int(scale)}',
                'training_data': 'human dev de novo only (pb_chr1 + t1_realont chr1-8)',
                'n_features': len(FEATURES_DENOVO),
                'min_prob': 0.0,
            },
            min_prob=0.0,
        )
        p = out_dir / f'denovo_gbdt_s{int(scale)}.json'
        p.write_text(json.dumps(model, indent=2) + '\n')
        print(f'Wrote {p} ({p.stat().st_size/1024:.1f} KB)', flush=True)


if __name__ == '__main__':
    main()
