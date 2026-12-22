#!/usr/bin/env python3
"""Train a unified, platform-augmented 36-feature pure-Rust GBDT NovelPriorModel.

Jointly trains on PacBio (J-0 and optionally J-emp) and realistic truncated ONT (T1_realont)
candidates with strict chromosome-grouped cross-validation (odd chroms vs even chroms) so
out-of-chromosome evaluation is completely leakage-free on every dataset.

Exports `model_odd_cv.json`, `model_even_cv.json`, and `model_full.json` in Marlin's
NovelPriorModel JSON format and checks exact numerical equivalence against scikit-learn.
"""
import argparse, gzip, json, re
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score, average_precision_score

ROOT = Path('/scratch1/txp-discovery-recomb2027')
TRUTH_GTF = ROOT / 'experiments/revision_r1/evaluation_baseline/inputs/truth/truth_expressed.gtf'
SUPPLIED_W25 = ROOT / 'experiments/revision_r2/development/withhold_sweep/annotations/annotation_w25.gtf'

FEATURES_36 = [
    'n_compatible', 'n_unique', 'frac_locus_reads', 'full_chain_reads', 'exact_chain_reads',
    'n_novel_junctions', 'novel_ends', 'n_nic', 'n_nnc', 'novel_splice', 'min_jxn_support',
    'min_jxn_ratio', 'sup5', 'sup3', 'polya_frac', 'mad5', 'mad3', 'end5_annot', 'end3_annot',
    'tx_length', 'n_exons', 'is_subchain', 'is_superchain', 'end_variant', 'locus_depth',
    'canon_all', 'n_noncanon', 'min_annot_jxn_dist', 'max_annot_jxn_ratio',
    'genomic_a_frac_3p', 'max_a_run_3p', 'min_adj_jxn_phasing',
    'lib_p5_hat', 'lib_p3_hat', 'is_ic_subchain_pool', 'ic_subchain_max_ext',
]

TX_RE = re.compile(r'transcript_id "([^"]+)"')


def load_chains_from_gtf(path: Path):
    exons_by_tx = {}
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt') as fh:
        for line in fh:
            if not line or line[0] == '#':
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 9 or parts[2] != 'exon':
                continue
            m = TX_RE.search(parts[8])
            if not m:
                continue
            tid = m.group(1)
            chrom, start, end, strand = parts[0], int(parts[3]) - 1, int(parts[4]), parts[6]
            exons_by_tx.setdefault(tid, (chrom, strand, []))[2].append((start, end))
    chains = set()
    for chrom, strand, exs in exons_by_tx.values():
        if len(exs) < 2:
            continue
        exs.sort()
        introns = tuple((exs[i][1], exs[i + 1][0]) for i in range(len(exs) - 1))
        chains.add((chrom, strand, introns))
    return chains


def exons_str_to_chain(chrom: str, strand: str, exons_str: str):
    if not isinstance(exons_str, str) or ',' not in exons_str:
        return None
    exs = []
    for tok in exons_str.split(','):
        a, b = tok.split('-')
        exs.append((int(a), int(b)))
    if len(exs) < 2:
        return None
    exs.sort()
    introns = tuple((exs[i][1], exs[i + 1][0]) for i in range(len(exs) - 1))
    return (chrom, strand, introns)


def is_even_chrom(chrom: str) -> bool:
    c = chrom.replace('chr', '')
    if c.isdigit():
        return int(c) % 2 == 0
    return c in ('X', 'M', 'MT')


def export_hgb_to_marlin_json(clf: HistGradientBoostingClassifier, features, scale: float,
                              lo: float, hi: float, c_min: float, c_max: float, meta: dict,
                              min_prob: float = 0.20):
    base_score = float(clf._baseline_prediction.ravel()[0])
    trees = []
    for pred_row in clf._predictors:
        tree = pred_row[0]
        nodes = tree.nodes
        n = len(nodes)
        feat, thresh, left, right, def_left, val = [], [], [], [], [], []
        for i in range(n):
            nd = nodes[i]
            if nd['is_leaf']:
                feat.append(-1)
                thresh.append(0.0)
                left.append(0)
                right.append(0)
                def_left.append(True)
                val.append(float(nd['value']))
            else:
                th = float(nd['num_threshold'])
                if np.isposinf(th):
                    th = 1e308
                elif np.isneginf(th):
                    th = -1e308
                feat.append(int(nd['feature_idx']))
                thresh.append(th)
                left.append(int(nd['left']))
                right.append(int(nd['right']))
                def_left.append(bool(nd['missing_go_to_left']))
                val.append(0.0)
        trees.append({
            'feature': feat,
            'threshold': thresh,
            'left': left,
            'right': right,
            'default_left': def_left,
            'value': val,
        })
    return {
        'name': meta.get('name', 'r4_1_gbdt_multi'),
        'features': list(features),
        'logodds_lo': lo,
        'logodds_hi': hi,
        'c_min': c_min,
        'c_max': c_max,
        'gbdt': {
            'base_score': base_score,
            'scale': scale,
            'min_prob': min_prob,
            'trees': trees,
        },
        'meta': meta,
    }


def eval_exported(obj, X_arr):
    g = obj['gbdt']
    out = np.full(len(X_arr), g['base_score'], dtype=np.float64)
    for tr in g['trees']:
        f, th, l, r, dl, v = tr['feature'], tr['threshold'], tr['left'], tr['right'], tr['default_left'], tr['value']
        for row_i in range(len(X_arr)):
            idx = 0
            while True:
                fi = f[idx]
                if fi < 0:
                    out[row_i] += v[idx]
                    break
                xv = X_arr[row_i, fi]
                go_l = dl[idx] if np.isnan(xv) else (xv <= th[idx])
                idx = l[idx] if go_l else r[idx]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dataset', action='append', required=True,
                    help='name:weight:path_to_candidates_tsv (repeatable)')
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--scale', type=float, default=22.0)
    ap.add_argument('--min-prob', type=float, default=0.20)
    ap.add_argument('--max-iter', type=int, default=120)
    ap.add_argument('--max-depth', type=int, default=5)
    ap.add_argument('--learning-rate', type=float, default=0.07)
    ap.add_argument('--l2-reg', type=float, default=3.0)
    ap.add_argument('--min-samples-leaf', type=int, default=40)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print('Loading truth & supplied w25 chains...', flush=True)
    truth_chains = load_chains_from_gtf(TRUTH_GTF)
    sup_chains = load_chains_from_gtf(SUPPLIED_W25)
    target_chains = truth_chains - sup_chains
    print(f'truth={len(truth_chains)} supplied_w25={len(sup_chains)} novel_target={len(target_chains)}', flush=True)

    frames = []
    for spec in args.dataset:
        name, w_str, path = spec.split(':', 2)
        wt = float(w_str)
        df = pd.read_csv(path, sep='\t', na_values=['NA', 'NaN'])
        df = df[(df['is_annotated'] == False) & (df['is_multiexon'] == True)].copy()
        y = np.zeros(len(df), dtype=np.int32)
        keep = np.ones(len(df), dtype=bool)
        for i, (ch, st, exs, is_sup) in enumerate(zip(df['chrom'], df['strand'], df['exons'], df['is_superchain'])):
            ck = exons_str_to_chain(ch, st, exs)
            if ck is not None and ck in target_chains:
                y[i] = 1
            elif ck is not None and ck in truth_chains and ck in sup_chains:
                # Same intron chain as an expressed annotated transcript (e.g. J-emp end-variant):
                # exclude from training negatives so the GBDT never suppresses jittered known-chain recovery.
                keep[i] = False
        df['y'] = y
        df = df[keep].copy()
        y = df['y'].to_numpy(dtype=np.int32)
        df['dataset'] = name
        # Normalize weight so total dataset weight is proportional to `wt` (balanced across datasets)
        df['sample_weight'] = wt / max(1, len(df)) * 100000.0
        print(f'[{name}] n={len(df)} pos={y.sum()} ({100.0*y.mean():.2f}%) weight_mult={wt}', flush=True)
        frames.append(df)

    all_df = pd.concat(frames, ignore_index=True)
    X = all_df[FEATURES_36].to_numpy(dtype=np.float64)
    y = all_df['y'].to_numpy(dtype=np.int32)
    sw = all_df['sample_weight'].to_numpy(dtype=np.float64)
    even_mask = np.array([is_even_chrom(c) for c in all_df['chrom']])
    odd_mask = ~even_mask

    hgb_kwargs = dict(
        max_iter=args.max_iter,
        max_depth=args.max_depth,
        learning_rate=args.learning_rate,
        l2_regularization=args.l2_reg,
        min_samples_leaf=args.min_samples_leaf,
        max_bins=128,
        random_state=20261217,
    )

    clf_odd = HistGradientBoostingClassifier(**hgb_kwargs)
    clf_odd.fit(X[odd_mask], y[odd_mask], sample_weight=sw[odd_mask])
    p_even = clf_odd.predict_proba(X[even_mask])[:, 1]

    clf_even = HistGradientBoostingClassifier(**hgb_kwargs)
    clf_even.fit(X[even_mask], y[even_mask], sample_weight=sw[even_mask])
    p_odd = clf_even.predict_proba(X[odd_mask])[:, 1]

    oof = np.zeros(len(all_df))
    oof[even_mask] = p_even
    oof[odd_mask] = p_odd

    metrics = {}
    for ds in all_df['dataset'].unique():
        m = (all_df['dataset'] == ds).to_numpy()
        auc = float(roc_auc_score(y[m], oof[m]))
        ap_s = float(average_precision_score(y[m], oof[m]))
        m_ev = m & even_mask
        auc_ev = float(roc_auc_score(y[m_ev], oof[m_ev])) if m_ev.sum() > 0 else float('nan')
        ap_ev = float(average_precision_score(y[m_ev], oof[m_ev])) if m_ev.sum() > 0 else float('nan')
        metrics[ds] = {'oof_auc': round(auc, 5), 'oof_ap': round(ap_s, 5), 'even_auc': round(auc_ev, 5), 'even_ap': round(ap_ev, 5)}
        print(f'  OOF [{ds}]: AUC={auc:.4f} AP={ap_s:.4f} (even-only: AUC={auc_ev:.4f} AP={ap_ev:.4f})', flush=True)

    clf_full = HistGradientBoostingClassifier(**hgb_kwargs)
    clf_full.fit(X, y, sample_weight=sw)

    for tag, clf in [('odd_cv', clf_odd), ('even_cv', clf_even), ('full', clf_full)]:
        obj = export_hgb_to_marlin_json(
            clf, FEATURES_36, scale=args.scale, lo=-220.0, hi=190.0, c_min=1.0, c_max=1000000.0,
            meta={
                'name': f'r4_1_gbdt_multi_{tag}',
                'n_train': int(odd_mask.sum() if tag == 'odd_cv' else (even_mask.sum() if tag == 'even_cv' else len(y))),
                'metrics': metrics,
                'scale': args.scale,
                'min_prob': args.min_prob,
            },
            min_prob=args.min_prob,
        )
        idx_chk = np.arange(min(500, len(X)))
        raw_sk = clf.decision_function(X[idx_chk])
        raw_ex = eval_exported(obj, X[idx_chk])
        max_diff = float(np.max(np.abs(raw_sk - raw_ex)))
        print(f'Export fidelity [{tag}]: max |sklearn - exported| = {max_diff:.2e}', flush=True)
        assert max_diff < 1e-6, f'Export mismatch: {max_diff}'
        (outdir / f'model_{tag}.json').write_text(json.dumps(obj, separators=(',', ':'), allow_nan=False) + '\n')

    counts = {f: 0 for f in FEATURES_36}
    for tr in obj['gbdt']['trees']:
        for fi in tr['feature']:
            if fi >= 0:
                counts[FEATURES_36[fi]] += 1
    top = sorted(counts.items(), key=lambda kv: -kv[1])[:15]
    print('Top split features:', top, flush=True)


if __name__ == '__main__':
    main()
