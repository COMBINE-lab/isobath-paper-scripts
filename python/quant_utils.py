"""Quantification data contracts shared by simulation and cross-platform evaluation.

Abundance is pooled over exact chromosome/strand/intron-chain equivalence classes. These are
chain-level estimates, not estimates for individual transcripts with different ends. Monoexons,
when requested, are keyed by exact boundaries. Global normalization includes incorrect calls.
"""
import collections
from datetime import datetime, timezone
import gzip
import hashlib
import importlib.metadata
import json
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from transcript_matching import chain_key, load_transcripts


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def file_info(path):
    p = Path(path).resolve()
    return dict(path=str(p), sha256=digest(p), bytes=p.stat().st_size)


def write_provenance(out, inputs, configuration):
    try:
        revision = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=Path(__file__).parent,
                                           text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        revision = None
    code = [Path(__file__), Path(__file__).with_name('transcript_matching.py'),
            Path(__file__).with_name('eval_quant.py'), Path(__file__).with_name('eval_quant_real.py')]
    code_records = []
    for path in code:
        data = path.read_bytes()
        code_records.append(dict(path=str(path.resolve()), bytes=len(data),
                                 sha256=hashlib.sha256(data).hexdigest(), source_utf8=data.decode()))
    result = dict(schema_version=2, created_utc=datetime.now(timezone.utc).isoformat(),
                  argv=sys.argv, configuration=configuration, git_head=revision,
                  python=sys.version, packages={p: importlib.metadata.version(p) for p in ['numpy', 'pandas', 'scipy']},
                  code=code_records,
                  inputs=[file_info(p) for p in sorted({str(Path(p).resolve()) for p in inputs})],
                  output=file_info(out))
    Path(str(out)+'.provenance.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')


def read_manifest(path, kind):
    p = Path(path).resolve()
    manifest = json.loads(p.read_text())
    if manifest.get('schema_version') != 1 or manifest.get('kind') != kind:
        raise ValueError(f'{p}: expected schema_version=1, kind={kind}')
    for entry in [manifest, *manifest['methods']]:
        for key in ['gtf', 'identify', 'stats', 'noise', 'counts', 'mass', 'truth_gtf', 'truth_counts']:
            if key in entry:
                entry[key] = str((p.parent / entry[key]).resolve())
    return manifest


def validate_values(values, label):
    if values.index.has_duplicates:
        raise ValueError(f'{label}: duplicate quantification IDs: {values.index[values.index.duplicated()].tolist()[:5]}')
    if values.index.isna().any() or any(not str(t).strip() for t in values.index):
        raise ValueError(f'{label}: empty quantification ID')
    values = pd.to_numeric(values, errors='raise').astype(float)
    if not np.isfinite(values.to_numpy()).all() or (values < 0).any():
        raise ValueError(f'{label}: abundance must be finite and nonnegative')
    return values


def read_count_table(path, id_column, value_column=None, excluded_columns=()):
    d = pd.read_csv(path, sep='\t', comment='#')
    if id_column not in d:
        raise ValueError(f'{path}: missing ID column {id_column}')
    if value_column is None:
        candidates = [c for c in d.columns if c not in {id_column, *excluded_columns}]
        if len(candidates) != 1:
            raise ValueError(f'{path}: specify one abundance column; found {candidates}')
        value_column = candidates[0]
    if value_column not in d:
        raise ValueError(f'{path}: missing abundance column {value_column}')
    return validate_values(d.set_index(id_column)[value_column], str(path))


def transcript_attributes(path):
    out = {}
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            a = line.rstrip('\n').split('\t')
            if len(a) != 9 or a[2] != 'transcript':
                continue
            attrs = dict(re.findall(r'(?:^|;)\s*([^;\s]+)\s+"([^"]*)"', a[8]))
            if 'transcript_id' not in attrs:
                raise ValueError(f'{path}: transcript record lacks transcript_id')
            tid = attrs['transcript_id']
            if tid in out:
                raise ValueError(f'{path}: duplicate transcript feature {tid}')
            out[tid] = attrs
    return out


def attribute_values(path, key, missing_zero=False):
    attrs = transcript_attributes(path)
    missing = [t for t, a in attrs.items() if key not in a]
    if missing and not missing_zero:
        raise ValueError(f'{path}: {len(missing)} transcript records lack {key}; examples {missing[:5]}')
    return validate_values(pd.Series({t: a.get(key, '0') for t, a in attrs.items()}, dtype=object), str(path))


def spec_entry(spec, lam=256, prior='g0'):
    name, rest = spec.split('=', 1)
    path, fmt = rest.rsplit(':', 1)
    p = Path(path)
    entry = dict(name=name, format=fmt)
    if fmt == 'marlin':
        d = p/'oracle' if (p/'oracle').is_dir() else p
        entry.update(gtf=str(d/f'solve.lambda{lam:g}.{prior}-rep.gtf'), identify=str(d/'solve.identify.tsv'),
                     stats=str(d/'loci.stats.tsv'), noise=str(d/'solve.identify.txt'), **{'lambda': lam, 'prior': prior})
    else:
        entry['gtf'] = str(p)
        if fmt == 'bambu':
            entry['counts'] = str(p.parent/'counts_transcript.txt')
        elif fmt == 'isoquant':
            entry['counts'] = str(p.parent/'OUT.discovered_transcript_counts.tsv')
        elif fmt == 'lraa':
            entry['counts'] = str(p.parent/'lraa.LRAA.ref-guided.quant.expr')
    return entry


def load_method(entry, include_mono=False, quantity='native'):
    """Return pooled raw abundance and an explicit audit record; never impute missing prediction IDs.

    Native uses each tool's intended relative-expression output (counts for long-read count tools,
    StringTie TPM). count_support substitutes StringTie longcov as a *sensitivity* analysis; it is
    support for a transfrag, not a validated replacement for StringTie's expression estimator.
    """
    e = dict(entry)
    gtf, fmt = e['gtf'], e['format']
    tx = load_transcripts(gtf)
    inputs = [gtf]
    target_audit = {}
    if fmt == 'marlin':
        inputs += [e['identify'], e['stats'], e['noise']]
        d = pd.read_csv(e['identify'], sep='\t')
        d = d[(d['lambda'] == e.get('lambda', 256)) & (d.prior == e.get('prior', 'g0')) & d.tier.isin(['identified', 'representative'])]
        if len(d) == 0 and tx:
            raise ValueError(f'{e["identify"]}: no selected rows for requested lambda/prior')
        stats = read_count_table(e['stats'], 'locus', 'n_reads')
        with open(e['noise']) as noise_file:
            eps_values = [line.rstrip().split('\t')[1] for line in noise_file if line.startswith('eps\t')]
        if len(eps_values) != 1:
            raise ValueError(f'{e["noise"]}: expected exactly one eps entry')
        eps = float(eps_values[0])
        if not np.isfinite(eps) or not 0 <= eps < 1:
            raise ValueError(f'{e["noise"]}: eps must be in [0,1)')
        if not d.locus.isin(stats.index).all():
            raise ValueError(f'{e["stats"]}: missing loci used by selected transcripts')
        ids = d.locus + '.' + d.path.str.replace('-', '_', regex=False)
        values = validate_values(pd.Series(d.theta_reported.to_numpy()*d.locus.map(stats).to_numpy()*(1-eps), index=ids), e['identify'])
        # The GTF and identify table must describe the same selected support, including zero calls.
        if set(values.index) != set(tx):
            raise ValueError(f'{gtf}: GTF/identify selected-ID mismatch: GTF-only {len(set(tx)-set(values.index))}, identify-only {len(set(values.index)-set(tx))}')
        unit = 'estimated_assigned_reads:theta_reported*locus_reads*(1-eps)'
    elif fmt == 'marlin_counts':
        inputs.append(e['counts'])
        if e.get('family_policy','representative_allocation') != 'representative_allocation':
            raise ValueError('Direct operational counts require family_policy=representative_allocation')
        d = pd.read_csv(e['counts'], sep='\t', keep_default_na=False)
        required = {'transcript_id', 'assigned_read_count', 'quantification_target', 'family_id'}
        if not required <= set(d):
            raise ValueError(f'{e["counts"]}: direct-count contract requires {sorted(required)}')
        values = validate_values(d.set_index('transcript_id').assigned_read_count, e['counts'])
        if set(values.index) != set(tx):
            raise ValueError(f'{gtf}: direct count rows must exactly equal representative GTF IDs; full-candidate abundance tables are separate')
        if not d.quantification_target.isin(['transcript', 'family']).all():
            raise ValueError('quantification_target must be transcript or family')
        families = d[d.quantification_target == 'family']
        if families.family_id.isin(['', '.']).any() or families.family_id.duplicated().any():
            raise ValueError('Each family allocation needs one nonempty unique family_id')
        if d.loc[d.quantification_target == 'transcript', 'family_id'].isin(families.family_id).any():
            raise ValueError('Family totals and individual members cannot both enter the reported count panel')
        panel = e.get('reporting_panel', 'representative_allocation')
        if panel not in ['representative_allocation', 'identified_only']:
            raise ValueError('reporting_panel must be representative_allocation or identified_only')
        target_audit = dict(reporting_panel=panel, family_policy='representative_allocation', n_family_allocations=len(families),
                            family_allocated_read_mass=float(values.loc[families.transcript_id].sum()),
                            n_identified_transcripts=int((d.quantification_target == 'transcript').sum()))
        if 'mass' in e:
            inputs.append(e['mass'])
            mass = pd.read_csv(e['mass'], sep='\t')
            mass = mass[(mass['lambda'] == e.get('lambda', 256)) & (mass.prior == e.get('prior', 'g0'))]
            fields = ['total_modeled_reads', 'reported_assigned_reads', 'unreported_assigned_reads',
                      'background_assigned_reads', 'unexplained_reads']
            for field in fields:
                validate_values(mass.set_index('locus')[field], e['mass'])
            totals = mass[fields].sum()
            if not np.isclose(totals.total_modeled_reads, totals[fields[1:]].sum(), atol=1e-3, rtol=1e-8):
                raise ValueError('Modeled-read mass accounting does not conserve read counts')
            if not np.isclose(totals.reported_assigned_reads, values.sum(), atol=1e-3, rtol=1e-8):
                raise ValueError('Reported count table and mass accounting disagree')
            target_audit['all_structure_mass_accounting'] = dict(totals)
            target_audit['all_structure_mass_fractions'] = {field:float(totals[field]/totals.total_modeled_reads) if totals.total_modeled_reads else None for field in fields[1:]}
            target_audit['mass_accounting_scope'] = 'All candidate mono- and multi-exon signal plus background; diagnostic only, not the eligible-structure normalization denominator'
        if panel == 'identified_only':
            keep = set(d.loc[d.quantification_target == 'transcript', 'transcript_id'])
            tx = {t:v for t,v in tx.items() if t in keep}
            values = values.loc[sorted(keep)]
        unit = 'posterior_assigned_read_count'
    elif fmt == 'bambu':
        inputs.append(e['counts'])
        values = read_count_table(e['counts'], 'TXNAME', e.get('column'), ('GENEID',))
        unit = 'estimated_assigned_reads'
    elif fmt == 'isoquant':
        inputs.append(e['counts'])
        values = read_count_table(e['counts'], 'feature_id', e.get('column', 'count'))
        unit = 'discovered_model_read_counts'
    elif fmt == 'lraa':
        inputs.append(e['counts'])
        values = read_count_table(e['counts'], 'transcript_id', e.get('column', 'all_reads'))
        unit = 'estimated_assigned_reads'
    elif fmt == 'stringtie':
        column = e.get('column', 'longcov' if quantity == 'count_support' else 'TPM')
        values = attribute_values(gtf, column, missing_zero=(column == 'longcov'))
        unit = 'transfrag_long_read_support' if column == 'longcov' else 'TPM'
    else:
        raise ValueError(f'unknown quantification format {fmt}')
    missing = set(tx)-set(values.index)
    # A frozen legacy output can explicitly record an unavailable estimate as zero. This must name
    # every affected ID and explain the decision; it is never inferred from a missing table row.
    exceptions = e.get('missing_quant_ids_as_zero', {})
    if not isinstance(exceptions, dict) or any(not str(reason).strip() for reason in exceptions.values()):
        raise ValueError('missing_quant_ids_as_zero must map exact IDs to nonempty reasons')
    if missing != set(exceptions):
        raise ValueError(f'{gtf}: {len(missing)} GTF IDs lack quantification; examples {sorted(missing)[:5]}; explicit exception IDs must match exactly')
    if missing:
        values = pd.concat([values, pd.Series({t:0.0 for t in sorted(missing)})])
    pooled = collections.defaultdict(float)
    n_eligible = 0
    for t, v in tx.items():
        key = chain_key(v, include_mono)
        if key is not None:
            pooled[key] += float(values[t])
            n_eligible += 1
    extra = set(values.index)-set(tx)
    audit = dict(name=e['name'], format=fmt, native_unit=unit, quantity=quantity, n_gtf=len(tx),
                 n_eligible_transcripts=n_eligible, n_chains=len(pooled), n_extra_quant_ids=len(extra),
                 missing_quant_ids_as_zero=exceptions,
                 extra_quant_mass=float(values.loc[sorted(extra)].sum()) if extra else 0.0,
                 eligible_mass=sum(pooled.values()), entry=e, **target_audit)
    return dict(pooled), audit, inputs


def normalize(values):
    total = sum(values.values())
    if not np.isfinite(total) or total < 0:
        raise ValueError('invalid total abundance')
    return {k: v/total*1e6 if total else 0.0 for k, v in values.items()}


def metrics(est, tru):
    """Explicit positive-pair ratios, zero-aware errors, and separately named log1p diagnostics."""
    x, y = np.asarray(est, float), np.asarray(tru, float)
    if x.shape != y.shape or x.ndim != 1 or not np.isfinite(x).all() or not np.isfinite(y).all() or (x < 0).any() or (y < 0).any():
        raise ValueError('metrics require aligned finite nonnegative one-dimensional arrays')
    both = (x > 0) & (y > 0)
    one = (x > 0) | (y > 0)
    lfc = np.abs(np.log2(x[both]/y[both]))
    log_delta = np.abs(np.log2(x+1)-np.log2(y+1))
    rho = float(spearmanr(x, y).statistic) if len(x)>1 and np.ptp(x)>0 and np.ptp(y)>0 else np.nan
    lx, ly = np.log2(x+1), np.log2(y+1)
    pearson = float(np.corrcoef(lx, ly)[0, 1]) if len(x)>1 and np.ptp(lx)>0 and np.ptp(ly)>0 else np.nan
    return dict(n=len(x), n_both_positive=int(both.sum()), n_either_positive=int(one.sum()),
                n_one_zero=int((one & ~both).sum()), spearman=rho, pearson_log2p1=pearson,
                mard=float(np.mean(np.abs(x[one]-y[one])/(x[one]+y[one]))) if one.any() else np.nan,
                l1_mass_fraction=float(np.abs(x-y).sum()/1e6),
                median_abs_log2fc_positive=float(np.median(lfc)) if len(lfc) else np.nan,
                median_fold_difference_positive=float(2**np.median(lfc)) if len(lfc) else np.nan,
                within_2fold_positive=float((lfc<=1).mean()) if len(lfc) else np.nan,
                within_2fold_either=float((lfc<=1).sum()/one.sum()) if one.any() else np.nan,
                median_fold_difference_log2p1=float(2**np.median(log_delta)) if len(x) else np.nan,
                within_2fold_log2p1=float((log_delta<=1).mean()) if len(x) else np.nan)


def score_view(name, view, x, y, keys, conditional=False):
    # Mono keys contain a text tag; multi-exon keys contain coordinate pairs.
    keys = sorted(keys, key=repr)
    a, b = {k:x.get(k,0) for k in keys}, {k:y.get(k,0) for k in keys}
    if conditional:
        a, b = normalize(a), normalize(b)
    return dict(method=name, view=view, normalization='shared_view_mass' if conditional else 'all_eligible_mass',
                **metrics([a[k] for k in keys], [b[k] for k in keys]))
