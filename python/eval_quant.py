"""Chain-level abundance accuracy against simulated source-read counts.

All predictions, including incorrect chains, enter each method's global denominator. Truth and
predictions sharing an exact chromosome/strand/intron chain are pooled before scoring. The global
expressed and union views retain missing/incorrect mass; common_global uses those same denominators.
matched_conditional and common_conditional renormalize BOTH vectors on the explicitly shared set.
These conditional views isolate quantification conditional on discovery and do not measure discovery.

Native abundances use Marlin theta*locus_reads*(1-eps), Bambu counts, IsoQuant discovered-model counts,
LRAA all_reads, and StringTie TPM. These are each tool's reported expression estimators; they are not
identical observation models. --quantity count_support substitutes StringTie longcov as a labeled
sensitivity analysis, not a validated expression replacement. Outputs use relative units per million.

Usage: uv run python eval_quant.py --manifest simulation.manifest.json --out quant.tsv
Legacy input specs remain available: --truth truth.gtf --truth-cache truth_reads.tsv
  --quant marlin=run_dir:marlin bambu=pred.gtf:bambu ... --out quant.tsv
"""
import argparse
import collections
import gzip
import json
from pathlib import Path

import pandas as pd

from quant_utils import (chain_key, digest, load_method, load_transcripts, metrics, normalize, read_count_table,
                         read_manifest, score_view, spec_entry, write_provenance)


def truth_counts(path, cache=None):
    """Load an explicit source-count table, or derive it from the per-read assignment table."""
    if cache and Path(cache).exists():
        return read_count_table(cache, 'transcript', 'reads')
    if not path:
        raise ValueError('provide --truth-cache or --read-to-isoform')
    c = collections.Counter()
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) < 2:
                raise ValueError(f'{path}: malformed read-to-isoform row')
            if p[0].lower() in ('read_id', 'read', 'readname') and p[1].lower() in ('transcript', 'transcript_id', 'isoform'):
                continue
            c[p[1]] += 1
    out = pd.Series(c, name='reads').rename_axis('transcript')
    if cache:
        out.reset_index().to_csv(cache, sep='\t', index=False)
    return out


def evaluate(truth, methods, fixed_common=None):
    """Inputs are pooled nonnegative raw chain abundances; useful for small contract tests."""
    truth = {k:v for k,v in truth.items() if v > 0}
    if not truth:
        raise ValueError('no expressed truth structures in the evaluation domain')
    if not methods:
        raise ValueError('no methods supplied')
    tru = normalize(truth)
    estimates = {name:normalize(v) for name,v in methods.items()}
    common = set(tru).intersection(*(set(v) for v in estimates.values()))
    if fixed_common is not None and not set(fixed_common) <= set(tru):
        raise ValueError('Fixed common targets must be expressed truth chains in the evaluation domain')
    universe = set(tru).union(*(set(v) for v in estimates.values()))
    rows = []
    for name, est in estimates.items():
        shared = set(est)&set(tru)
        diagnostics = dict(n_pred_chains=len(est), n_truth_chains=len(tru), n_matched_chains=len(shared),
                           fp_mass_fraction=sum(v for k,v in est.items() if k not in tru)/1e6,
                           missed_truth_mass_fraction=sum(v for k,v in tru.items() if k not in est)/1e6,
                           n_false_chains=len(set(est)-set(tru)))
        views = [
            ('expressed_global', set(tru), False), ('union_global', universe, False),
            ('matched_global', shared, False), ('matched_conditional', shared, True),
            ('common_global', common, False), ('common_conditional', common, True),
        ]
        if fixed_common is not None:
            views += [('fixed_common_global', set(fixed_common), False),
                      ('fixed_common_conditional', set(fixed_common), True)]
        for view, keys, conditional in views:
            rows.append(dict(**score_view(name, view, est, tru, keys, conditional), **diagnostics))
    return pd.DataFrame(rows)


def fixed_targets(path, truth_gtf, count_file, include_mono):
    data = json.loads(Path(path).read_text())
    if (data.get('schema') != 'fixed_common_chain_targets_v1'
            or data.get('truth_gtf_sha256') != digest(truth_gtf)
            or data.get('truth_counts_sha256') != digest(count_file)
            or data.get('include_mono') != include_mono):
        raise ValueError('Fixed target contract or truth/domain hashes do not match this evaluation')
    def tuples(x):
        return tuple(tuples(v) for v in x) if isinstance(x, list) else x
    targets = [tuples(x) for x in data['targets']]
    if len(targets) != len(set(targets)):
        raise ValueError('Fixed common target file has duplicate targets')
    return set(targets)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--manifest')
    ap.add_argument('--truth')
    ap.add_argument('--read-to-isoform')
    ap.add_argument('--truth-cache')
    ap.add_argument('--quant', nargs='+')
    ap.add_argument('--lambda', dest='lam', type=float, default=256)
    ap.add_argument('--prior', default='g0')
    ap.add_argument('--quantity', choices=['native', 'count_support'], default='native')
    ap.add_argument('--include-mono', action='store_true')
    ap.add_argument('--fixed-common-targets', help='Frozen baseline all-method common targets; missing variant chains remain zero')
    ap.add_argument('--write-common-targets', help='Create an immutable JSON common-target file from the current baseline methods')
    ap.add_argument('--identified-only-diagnostic', action='store_true', help='Add separately named conditional diagnostics for identified direct-count calls')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    inputs = []
    if a.manifest:
        if any([a.truth, a.quant, a.truth_cache, a.read_to_isoform]):
            ap.error('--manifest cannot be combined with legacy input arguments')
        m = read_manifest(a.manifest, 'simulation')
        truth_gtf, count_file, entries = m['truth_gtf'], m['truth_counts'], m['methods']
        tc = truth_counts(None, count_file)
        inputs += [a.manifest, count_file]
    else:
        if not a.truth or not a.quant:
            ap.error('provide --manifest or --truth and --quant')
        truth_gtf, entries = a.truth, [spec_entry(s, a.lam, a.prior) for s in a.quant]
        count_file = a.truth_cache or a.read_to_isoform
        tc = truth_counts(a.read_to_isoform, a.truth_cache)
        inputs += [p for p in [a.read_to_isoform, a.truth_cache] if p]
    tx = load_transcripts(truth_gtf)
    inputs.append(truth_gtf)
    tru = collections.defaultdict(float)
    for tid, t in tx.items():
        key = chain_key(t, a.include_mono)
        if key is not None:
            tru[key] += float(tc.get(tid, 0))
    methods, audits = {}, []
    for e in entries:
        if e['name'] in methods:
            raise ValueError(f'duplicate method name {e["name"]}')
        values, audit, files = load_method(e, a.include_mono, a.quantity)
        methods[e['name']] = values
        audits.append(audit)
        inputs += files
    targets = None
    if a.fixed_common_targets:
        targets = fixed_targets(a.fixed_common_targets, truth_gtf, count_file, a.include_mono)
        inputs.append(a.fixed_common_targets)
    if a.write_common_targets:
        common = {k for k,v in tru.items() if v > 0}.intersection(*(set(v) for v in methods.values()))
        payload = dict(schema='fixed_common_chain_targets_v1', truth_gtf_sha256=digest(truth_gtf),
                       truth_counts_sha256=digest(count_file), include_mono=a.include_mono,
                       baseline_methods=[e['name'] for e in entries],
                       targets=sorted(common, key=repr), source_inputs=[dict(path=str(Path(p).resolve()), sha256=digest(p)) for p in sorted(set(inputs))])
        with open(a.write_common_targets, 'x') as f:
            json.dump(payload, f, indent=2)
            f.write('\n')
    out = evaluate(tru, methods, targets)
    if a.identified_only_diagnostic:
        for e in entries:
            if e['format'] != 'marlin_counts':
                continue
            vals, audit, _ = load_method(dict(e, reporting_panel='identified_only'), a.include_mono, a.quantity)
            diag = evaluate(tru, {e['name']:vals}, targets)
            diag = diag[diag.view.isin(['matched_conditional', 'fixed_common_conditional'])].copy()
            diag['view'] = 'identified_only_'+diag.view
            out = pd.concat([out, diag], ignore_index=True)
            audits.append(audit)
    out.insert(2, 'quantity', a.quantity)
    out.to_csv(a.out, sep='\t', index=False, float_format='%.8g')
    write_provenance(a.out, inputs, dict(schema='chain_quantification_v2', include_mono=a.include_mono,
                     chain_key='chromosome,strand,exact_introns; exact mono boundaries when included',
                     quantity=a.quantity, methods=audits, truth_eligible_mass=sum(tru.values()),
                     fixed_common_targets=a.fixed_common_targets, identified_only_diagnostic=a.identified_only_diagnostic,
                     truth_count_ids_outside_gtf=len(set(tc.index)-set(tx)),
                     truth_count_mass_outside_gtf=float(tc.loc[~tc.index.isin(tx)].sum()),
                     caveat='Count tools and StringTie TPM use different expression observation models; count_support uses transfrag support only. Conditional views condition on successful discovery.'))
    print(out[['method','view','n','spearman','mard','median_fold_difference_positive','within_2fold_either','fp_mass_fraction']].to_string(index=False))


if __name__ == '__main__':
    main()
