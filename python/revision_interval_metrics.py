"""Explicit transcript/family theta coverage against realized source fractions; no count-interval conversion."""
import collections

import numpy as np
import pandas as pd


def true(value):return str(value).lower()=='true'


def interval_status_columns(counts):
    """Legacy rows remain explicitly unknown; optimizer-limited intervals stay in coverage."""
    counts=counts.copy()
    fields={'interval_status','interval_nonconverged_fits','interval_max_optimality_gap'}
    present=fields&set(counts.columns)
    if present and present!=fields:raise ValueError('Incomplete interval solver-status columns')
    if not present:
        counts['interval_status']='legacy_status_unavailable'
        counts['interval_nonconverged_fits']=np.nan;counts['interval_max_optimality_gap']=np.nan
        return counts
    allowed={'not_computed','converged_outer_bound','conservative_optimizer_limit'}
    if not counts.interval_status.isin(allowed).all():raise ValueError('Unknown interval solver status')
    for field in ['interval_nonconverged_fits','interval_max_optimality_gap']:
        counts[field]=pd.to_numeric(counts[field].replace({'NaN':np.nan,'nan':np.nan,'':np.nan}),errors='raise')
    n=counts.interval_nonconverged_fits;gap=counts.interval_max_optimality_gap
    if not np.isfinite(n).all() or (n<0).any() or (n!=np.floor(n)).any():raise ValueError('Interval nonconverged-fit count must be a nonnegative integer')
    computed=counts.interval_status!='not_computed'
    if gap[computed].isna().any() or (gap[computed]<0).any():raise ValueError('Computed interval optimality gap must be nonnegative; +inf is allowed')
    disabled=~computed
    if (n[disabled]!=0).any() or gap[disabled].notna().any() or counts.loc[disabled,['theta_lo','theta_hi']].notna().any().any():
        raise ValueError('not_computed intervals require missing endpoints/gap and zero profile failures')
    # A full-fit failure can limit the interval even when every profile fit converged, so a
    # conservative status with zero profile failures is valid. Full-fit status is separate.
    if (n[counts.interval_status=='converged_outer_bound']!=0).any():raise ValueError('Converged interval cannot have nonconverged profile fits')
    if not np.isfinite(gap[counts.interval_status=='converged_outer_bound']).all():raise ValueError('Converged interval must have a finite optimality gap')
    return counts


def interval_diagnostics(counts,families,identify,truthcheck,source_counts,lam,prior='g0',support=None):
    """The truth denominator includes all true signal-source reads assigned to a modeled locus.

    Projection/candidate/report eligibility and zero-truth false targets remain visible. A family
    target sums truth assigned to every member path, never just its operational representative.
    Coverage is a realized-source diagnostic of conditional theta intervals, not nominal population
    coverage or an interval for posterior assigned_read_count.
    """
    counts=interval_status_columns(counts)
    tc=truthcheck.copy();source_counts=dict(source_counts.items())
    if tc.transcript.duplicated().any():raise ValueError('Each truth transcript must have one graph-assignment record')
    if not set(tc.transcript)<=set(source_counts):raise ValueError('Every truth transcript needs an explicit source count')
    tc['source_reads']=tc.transcript.map(source_counts).astype(float)
    if not np.isfinite(tc.source_reads).all() or (tc.source_reads<0).any():raise ValueError('Invalid source read counts')
    assigned=tc.in_locus.map(true)&tc.locus.ne('.')
    projected=assigned&tc.projected_path_in_graph.map(true)&tc.intron_chain_preserved.map(true)&tc.path.ne('.')
    totals=tc[assigned].groupby('locus').source_reads.sum()
    candidate=identify[(identify['lambda']==lam)&(identify.prior==prior)].copy()
    if candidate.duplicated(['locus','path']).any():raise ValueError('Duplicate candidate path records')
    candidates=set(zip(candidate.locus,candidate.path))
    candidate_by_id={f'{r.locus}.{r.path.replace("-","_")}':r for r in candidate.itertuples()}
    fam=families[(families['lambda']==lam)&(families.prior==prior)]
    family_by_id={f'{r.locus}.{r.family}':r for r in fam.itertuples()}
    if len(family_by_id)!=len(fam):raise ValueError('Duplicate family records')
    path_reads=tc[projected].groupby(['locus','path']).source_reads.sum().to_dict()
    truth_ids=collections.defaultdict(list)
    for r in tc[projected].itertuples():truth_ids[r.locus,r.path].append(r.transcript)
    if counts.transcript_id.duplicated().any():raise ValueError('Duplicate reported count targets')
    targets=[];reported=set()
    for row in counts.itertuples():
        if not np.isfinite(row.theta) or not 0<=row.theta<=1 or not np.isfinite(row.interval_delta) or row.interval_delta<=0:
            raise ValueError('Theta and interval drop must be finite and in their declared domains')
        if row.interval_scope!='full_candidate_support_conditional':raise ValueError('Unexpected interval conditioning scope')
        if row.transcript_id not in candidate_by_id:raise ValueError('Reported target absent from candidate table')
        candidate_row=candidate_by_id[row.transcript_id]
        if candidate_row.locus!=row.locus:raise ValueError('Count target locus disagrees with candidate table')
        if row.quantification_target=='transcript':
            members={candidate_row.path}
        elif row.quantification_target=='family':
            if row.family_id not in family_by_id:raise ValueError('Family count target lacks full membership record')
            family=family_by_id[row.family_id];members=set(family.members.split(','))
            if family.locus!=row.locus or family.representative!=candidate_row.path:raise ValueError('Family representative mismatch')
            if not true(family.reported):raise ValueError('Operational family must be marked reported')
            if not np.isclose(row.theta,family.theta,atol=1e-8):raise ValueError('Reported family theta disagrees with pooled family target')
        else:raise ValueError('Interval target must be transcript or family')
        member_keys={(row.locus,path) for path in members}
        if not member_keys<=candidates:raise ValueError('Every interval target member must occur in full candidate support')
        if reported&member_keys:raise ValueError('Reported transcript/family targets overlap and double count members')
        reported|=member_keys
        mass=sum(path_reads.get(key,0) for key in member_keys);total=totals.get(row.locus,0.)
        fraction=mass/total if total else np.nan
        valid=bool(np.isfinite(row.theta_lo) and np.isfinite(row.theta_hi) and 0<=row.theta_lo<=row.theta_hi<=1)
        tids=sorted({tid for key in member_keys for tid in truth_ids.get(key,[])})
        targets.append(dict(transcript_id=row.transcript_id,locus=row.locus,quantification_target=row.quantification_target,
            family_id=row.family_id,n_member_paths=len(members),member_paths=','.join(sorted(members)),truth_transcript_ids=','.join(tids),
            theta=row.theta,theta_lo=row.theta_lo,theta_hi=row.theta_hi,assigned_read_count=row.assigned_read_count,
            interval_delta=row.interval_delta,interval_scope=row.interval_scope,source_reads_target=mass,source_reads_whole_locus=total,
            interval_status=row.interval_status,interval_nonconverged_fits=row.interval_nonconverged_fits,
            interval_max_optimality_gap=row.interval_max_optimality_gap,
            truth_fraction_whole_locus=fraction,target_has_source_truth=mass>0,valid_interval=valid,
            covered=bool(row.theta_lo-1e-9<=fraction<=row.theta_hi+1e-9) if valid and total>0 else np.nan,
            width=row.theta_hi-row.theta_lo if valid else np.nan,report_tier=candidate_row.tier,
            target_source_depth='0' if mass==0 else '1-9' if mass<10 else '10-29' if mass<30 else '30-99' if mass<100 else '100+',
            n_generated_full_reads=sum(support.get(tid,{}).get('n_generated_full',0) for tid in tids) if support is not None else np.nan,
            n_complete_aligned_reads=sum(support.get(tid,{}).get('n_complete_chain_ends50',0) for tid in tids) if support is not None else np.nan))
    detailed=pd.DataFrame(targets)
    if detailed.empty:
        detailed=pd.DataFrame({field:pd.Series(dtype=dtype) for field,dtype in {
            'transcript_id':'str','quantification_target':'str','report_tier':'str','target_source_depth':'str','interval_status':'str',
            'target_has_source_truth':'bool','valid_interval':'bool','truth_fraction_whole_locus':'float',
            'covered':'float','width':'float','theta':'float','interval_nonconverged_fits':'float','interval_max_optimality_gap':'float'}.items()})
    tc['projected_chain_eligible']=projected
    tc['candidate_supported']=[ok and (locus,path) in candidates for ok,locus,path in zip(projected,tc.locus,tc.path)]
    tc['reported_target_supported']=[ok and (locus,path) in reported for ok,locus,path in zip(projected,tc.locus,tc.path)]
    eligibility=[]
    for stage,mask in [('all_source_truth',np.ones(len(tc),bool)),('assigned_to_locus',assigned),('projected_chain_in_graph',projected),
                       ('exact_full_transcript_in_graph',tc.exact_full_transcript_in_graph.map(true)),
                       ('full_candidate_supported',tc.candidate_supported),('reported_target_supported',tc.reported_target_supported)]:
        eligibility.append(dict(stage=stage,n_truth_transcripts=int(np.sum(mask)),source_reads=float(tc.loc[mask,'source_reads'].sum()),
                                n_truth_total=len(tc),source_reads_total=float(tc.source_reads.sum())))
    rows=[]
    groups=[('all','all',detailed)]
    for field in ['quantification_target','report_tier','target_source_depth','interval_status']:
        groups.extend((field,str(level),group) for level,group in detailed.groupby(field))
    for field,level,group in groups:
        for panel,keep in [('all_reported_targets',np.ones(len(group),bool)),('positive_source_truth_targets',group.target_has_source_truth)]:
            selected=group[keep];usable=selected[selected.valid_interval&selected.truth_fraction_whole_locus.notna()]
            rows.append(dict(stratification=field,stratum=level,panel=panel,n_reported=len(selected),n_valid=len(usable),
                n_missing_or_invalid_interval=int((~selected.valid_interval).sum()),n_without_truth_locus_denominator=int(selected.truth_fraction_whole_locus.isna().sum()),
                n_zero_truth_targets=int((~selected.target_has_source_truth).sum()),coverage=float(usable.covered.mean()) if len(usable) else np.nan,
                n_converged_outer_bound=int(selected.interval_status.eq('converged_outer_bound').sum()),
                n_conservative_optimizer_limit=int(selected.interval_status.eq('conservative_optimizer_limit').sum()),
                n_not_computed=int(selected.interval_status.eq('not_computed').sum()),
                n_legacy_status_unavailable=int(selected.interval_status.eq('legacy_status_unavailable').sum()),
                profile_nonconverged_fits_total=selected.interval_nonconverged_fits.sum(min_count=1),
                max_interval_optimality_gap=selected.interval_max_optimality_gap.max(),
                median_width=float(usable.width.median()) if len(usable) else np.nan,
                median_abs_theta_error=float((usable.theta-usable.truth_fraction_whole_locus).abs().median()) if len(usable) else np.nan,
                target='transcript_or_full_family_theta_fraction',truth_denominator='all_signal_source_reads_assigned_to_locus_excluding_generated_background',
                coverage_denominator='Every finite valid interval with an available whole-locus truth denominator, including conservative optimizer limits; unavailable intervals remain counted explicitly',
                interpretation='Realized-signal-source conditional-theta coverage diagnostic; solver status stratified without excluding conservative bounds; not assigned-count intervals or nominal population coverage'))
    return pd.DataFrame(rows),detailed,pd.DataFrame(eligibility),tc
