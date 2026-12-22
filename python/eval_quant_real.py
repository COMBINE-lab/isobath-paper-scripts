"""Chain-level cross-platform abundance agreement, with no claim of quantification accuracy.

Each input must have explicit global expression units. Marlin's within-locus theta is multiplied by
locus read count before global normalization. Global views include all eligible predicted mass;
conditional views renormalize each platform on the same declared comparison set. Common views use
the identical set for every method. Differences may reflect platform effects, selection and estimator
bias. One sample's cross-platform agreement does not establish biological reproducibility or truth.

Usage: uv run python eval_quant_real.py --manifest real.manifest.json --out quant.tsv
Legacy input layout: --run-dir ../data/wtc11/run --out quant.tsv
"""
import argparse
import collections
from pathlib import Path

import pandas as pd

from quant_utils import (attribute_values, chain_key, load_method, load_transcripts, normalize,
                         read_count_table, read_manifest, score_view, spec_entry, write_provenance)


def structures(path):
    """Compatibility helper: transcript id -> exact chrom/strand/intron-chain key."""
    return {t:chain_key(v) for t,v in load_transcripts(path).items() if chain_key(v) is not None}


def gtf_attr(path, key):
    return attribute_values(path, key).to_dict()


def table(path):
    """Compatibility helper for legacy end-support scripts; one explicitly numeric final column."""
    d = pd.read_csv(path, sep='\t', comment='#', nrows=0)
    return read_count_table(path, d.columns[0], d.columns[-1]).to_dict()


def by_chain(gtf, values):
    out = collections.defaultdict(float)
    for t,ch in structures(gtf).items():
        if t not in values:
            raise ValueError(f'{gtf}: missing quantification for {t}')
        out[ch] += values[t]
    return dict(out)


def evaluate(est, datasets=('pacbio','ont')):
    pds, ods = datasets
    names = sorted({m for m,ds in est})
    if not names or any((m,ds) not in est for m in names for ds in datasets):
        raise ValueError('every method must have both datasets; incomplete method pairs are not skipped')
    vals = {key:normalize(v) for key,v in est.items()}
    common = set.intersection(*(set(v) for v in vals.values()))
    universe = set.union(*(set(v) for v in vals.values()))
    rows = []
    for name in names:
        p,o = vals[name,pds], vals[name,ods]
        shared = set(p)&set(o)
        for view,keys,conditional in [
            ('method_shared_global',shared,False), ('method_shared_conditional',shared,True),
            ('common_global',common,False), ('common_conditional',common,True), ('union_global',universe,False),
        ]:
            rows.append(dict(**score_view(name,view,p,o,keys,conditional), dataset_x=pds, dataset_y=ods,
                             n_pred_x=len(p), n_pred_y=len(o), n_shared=len(shared),
                             exclusive_mass_x=sum(v for k,v in p.items() if k not in o)/1e6,
                             exclusive_mass_y=sum(v for k,v in o.items() if k not in p)/1e6))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--manifest')
    g.add_argument('--run-dir')
    ap.add_argument('--datasets', nargs=2, default=['pacbio','ont'])
    ap.add_argument('--quantity', choices=['native','count_support'], default='native')
    ap.add_argument('--include-mono', action='store_true')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    inputs = []
    if a.manifest:
        m = read_manifest(a.manifest, 'real')
        entries = m['methods']
        inputs.append(a.manifest)
    else:
        entries = []
        for ds in a.datasets:
            b = Path(a.run_dir)/ds
            for spec in [f'marlin={b}:marlin', f'bambu={b}/baselines/bambu/bambu.expressed.gtf:bambu',
                         f'isoquant={b}/baselines/isoquant/OUT/OUT.transcript_models.gtf:isoquant',
                         f'stringtie3={b}/baselines/stringtie3.gtf:stringtie']:
                entries.append(dict(**spec_entry(spec), dataset=ds))
    est, audits = {}, []
    for e in entries:
        key = (e['name'],e['dataset'])
        if key in est or e['dataset'] not in a.datasets:
            raise ValueError(f'duplicate or unexpected method/dataset {key}')
        vals,audit,files = load_method(e,a.include_mono,a.quantity)
        est[key] = vals
        audits.append(audit)
        inputs += files
    out = evaluate(est,a.datasets)
    out.insert(2,'quantity',a.quantity)
    out.to_csv(a.out,sep='\t',index=False,float_format='%.8g')
    write_provenance(a.out,inputs,dict(schema='cross_platform_chain_quantification_v2',quantity=a.quantity,
                     datasets=a.datasets,include_mono=a.include_mono,methods=audits,
                     caveat='Agreement is not accuracy; platform effects and discovery selection remain. Count tools and StringTie TPM have different observation models. count_support substitutes StringTie transfrag support as a sensitivity check.'))
    print(out[['method','view','n','spearman','median_fold_difference_positive','median_fold_difference_log2p1','within_2fold_either']].to_string(index=False))


if __name__ == '__main__':
    main()
