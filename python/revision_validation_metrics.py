"""Pure scoring helpers for the frozen biological validation; no data access or parameter tuning."""
import collections
import itertools

import numpy as np
import pandas as pd

from quant_utils import chain_key,metrics,normalize,score_view
from transcript_matching import known_ids,match_transcripts,union_loci

END_TOLERANCES=(0,10,25,50,100)
BOOTSTRAP_SEED=2026091107
BOOTSTRAP_REPLICATES=2000


def structural_panels(predictions,truth,annotation,held):
    """All truth includes monoexons; IC panels are explicitly multi-exon only.

    Truth-stratum recall uses the global one-to-one assignment. Withheld discovery additionally
    asks which annotation-novel calls recover withheld truth, retaining ambiguous withheld IDs.
    Physical contigs, across strands, are the fixed SIRV bootstrap clusters.
    """
    if held-set(truth):raise ValueError('Withheld IDs absent from SIRV truth')
    clusters=sorted({tx.chrom for tx in truth.values()})
    known_chain=known_ids(truth,annotation)
    strata={'all':set(truth),'retained':set(truth)-held,'withheld':held,
            'annotation_chain_known':known_chain,'annotation_chain_novel':set(truth)-known_chain}
    rows=[];units=[];details=[]
    for method,pred in predictions.items():
        for metric,tol in [('intron_chain',None),*[('full',t) for t in END_TOLERANCES]]:
            p={k:v for k,v in pred.items() if metric=='full' or len(v.exons)>1}
            t={k:v for k,v in truth.items() if metric=='full' or len(v.exons)>1}
            matching=match_transcripts(p,t,tol);recovered=set(matching.values())
            label='unrestricted' if tol is None else tol
            for stratum,ids in strata.items():
                target=ids&set(t);n=len(target);hit=len(target&recovered)
                rows.append(dict(method=method,metric=metric,end_tolerance=label,stratum=stratum,
                                 n_truth=n,tp_truth=hit,n_pred=len(p) if stratum=='all' else np.nan,
                                 tp_pred=len(matching) if stratum=='all' else np.nan,
                                 precision=len(matching)/len(p) if p and stratum=='all' else (0. if stratum=='all' else np.nan),
                                 recall=hit/n if n else np.nan,
                                 f1=2*hit/(len(p)+n) if stratum=='all' and len(p)+n else np.nan,
                                 evaluation_unit='transcript_including_mono' if metric=='full' else 'multi_exon_transcript'))
                for cluster in clusters:
                    tt={tid for tid in target if t[tid].chrom==cluster}
                    pp={tid for tid in p if p[tid].chrom==cluster} if stratum=='all' else set()
                    units.append(dict(method=method,metric=metric,end_tolerance=label,stratum=stratum,unit=cluster,
                                      tp=len(tt&recovered),n_truth=len(tt),n_pred=len(pp) if stratum=='all' else np.nan))
            for tid,tx in t.items():
                details.append(dict(method=method,metric=metric,end_tolerance=label,transcript=tid,unit=tx.chrom,
                                    withheld=tid in held,annotation_chain_known=tid in known_chain,recovered=tid in recovered))
            if held:
                known=known_ids(p,annotation,tol)
                novel={tid:tx for tid,tx in p.items() if tid not in known}
                target={tid:tx for tid,tx in t.items() if tid in held}
                novel_matches=match_transcripts(novel,target,tol);rec=set(novel_matches.values())
                rows.append(dict(method=method,metric=metric,end_tolerance=label,stratum='withheld_discovery',
                    n_truth=len(target),tp_truth=len(rec),n_pred=len(novel),tp_pred=len(rec),
                    precision=len(rec)/len(novel) if novel else 0.,recall=len(rec)/len(target) if target else np.nan,
                    f1=2*len(rec)/(len(novel)+len(target)) if novel or target else np.nan,
                    withheld_indistinguishable_from_annotation=len(known_ids(target,annotation,tol)),
                    evaluation_unit='annotation_novel_calls_to_withheld_truth'))
                for cluster in clusters:
                    tt={tid for tid,tx in target.items() if tx.chrom==cluster}
                    units.append(dict(method=method,metric=metric,end_tolerance=label,stratum='withheld_discovery',unit=cluster,
                        tp=len(tt&rec),n_truth=len(tt),n_pred=sum(tx.chrom==cluster for tx in novel.values())))
        pc={chain_key(tx) for tx in pred.values() if len(tx.exons)>1}
        tc={chain_key(tx) for tx in truth.values() if len(tx.exons)>1};tp=len(pc&tc)
        rows.append(dict(method=method,metric='distinct_intron_chain',end_tolerance='unrestricted',stratum='all',
                         n_pred=len(pc),n_truth=len(tc),tp_pred=tp,tp_truth=tp,precision=tp/len(pc) if pc else 0.,
                         recall=tp/len(tc) if tc else np.nan,f1=2*tp/(len(pc)+len(tc)) if pc or tc else np.nan,
                         evaluation_unit='distinct_multi_exon_chain'))
        for cluster in clusters:
            units.append(dict(method=method,metric='distinct_intron_chain',end_tolerance='unrestricted',stratum='all',unit=cluster,
                              tp=sum(k[0]==cluster for k in pc&tc),n_truth=sum(k[0]==cluster for k in tc),n_pred=sum(k[0]==cluster for k in pc)))
    return pd.DataFrame(rows),pd.DataFrame(units),pd.DataFrame(details)


def structural_bootstrap(units,n=BOOTSTRAP_REPLICATES,seed=BOOTSTRAP_SEED,
                         resampling_unit='physical_SIRV_contig_across_strands',fixed_units=()):
    sampled=sorted(set(units.unit)-set(fixed_units));fixed=sorted(set(units.unit)&set(fixed_units))
    clusters=sampled+fixed;rng=np.random.default_rng(seed)
    weights=np.column_stack([rng.multinomial(len(sampled),np.full(len(sampled),1/len(sampled)),size=n),np.ones((n,len(fixed)))])
    rows=[];diff=[]
    for (metric,tol,stratum),group in units.groupby(['metric','end_tolerance','stratum'],sort=False):
        samples={};points={}
        for method,frame in group.groupby('method'):
            v=frame.set_index('unit').reindex(clusters)[['tp','n_truth','n_pred']].to_numpy(float)
            if not np.isfinite(v[:,:2]).all():raise ValueError('Every method must retain every physical SIRV cluster')
            total=v.sum(axis=0);boot=weights@v
            with np.errstate(invalid='ignore',divide='ignore'):
                values={'recall':boot[:,0]/boot[:,1]};point={'recall':total[0]/total[1]}
                if np.isfinite(v[:,2]).all():
                    values.update(precision=np.divide(boot[:,0],boot[:,2],out=np.zeros(n),where=boot[:,2]>0),
                                  f1=2*boot[:,0]/(boot[:,1]+boot[:,2]))
                    point.update(precision=total[0]/total[2] if total[2] else 0.,f1=2*total[0]/(total[1]+total[2]))
            samples[method]=values;points[method]=point
            for endpoint,arr in values.items():
                valid=arr[np.isfinite(arr)];lo,hi=np.percentile(valid,[2.5,97.5]) if len(valid) else (np.nan,np.nan)
                rows.append(dict(method=method,metric=metric,end_tolerance=tol,stratum=stratum,endpoint=endpoint,
                                 estimate=point[endpoint],lo=lo,hi=hi,n_finite_bootstrap=len(valid),n_bootstrap=n,seed=seed,
                                 n_units=len(sampled),n_fixed_units=len(fixed),resampling_unit=resampling_unit,interval_scope='conditional_saved_assemblies_and_fixed_off_region_errors' if fixed else 'conditional_saved_assemblies'))
        for first,second in itertools.combinations(sorted(samples),2):
            for endpoint in samples[first].keys()&samples[second].keys():
                values=samples[first][endpoint]-samples[second][endpoint];valid=values[np.isfinite(values)]
                lo,hi=np.percentile(valid,[2.5,97.5]) if len(valid) else (np.nan,np.nan)
                diff.append(dict(method=first,reference=second,metric=metric,end_tolerance=tol,stratum=stratum,endpoint=endpoint,
                                 difference=points[first][endpoint]-points[second][endpoint],lo=lo,hi=hi,n_finite_bootstrap=len(valid),
                                 n_bootstrap=n,seed=seed,resampling_unit=resampling_unit,interval_scope='conditional_saved_assemblies_and_fixed_off_region_errors' if fixed else 'conditional_saved_assemblies'))
    return pd.DataFrame(rows),pd.DataFrame(diff)


def fixed_chain_loci(models,annotation,sirv=False):
    """One fixed union-locus map shared by both platforms and all methods."""
    assigned,units=union_loci({'annotation':annotation,**models});mapping={}
    for label,transcripts in models.items():
        for tid,tx in transcripts.items():
            key=chain_key(tx)
            if key is None:continue
            unit=tx.chrom if sirv else assigned[label,tid]
            if key in mapping and mapping[key]!=unit:raise ValueError('One chain cannot span separate fixed loci')
            mapping[key]=unit
    return mapping,units


def within_locus_agreement(est,chain_loci,datasets=('pacbio','ont'),fixed_common=None,all_units=()):
    names=sorted({m for m,_ in est})
    if not names or any((name,dataset) not in est for name in names for dataset in datasets):
        raise ValueError('Every method must have both explicitly paired datasets')
    common=set.intersection(*(set(v) for v in est.values())) if fixed_common is None else set(fixed_common)
    by_unit=collections.defaultdict(set)
    for unit in all_units:by_unit[unit]=set()
    for values in est.values():
        for key in values:by_unit[chain_loci[key]].add(key)
    rows=[]
    for name in names:
        a,b=(est[name,ds] for ds in datasets)
        for unit,keys in sorted(by_unit.items()):
            x={k:a.get(k,0) for k in keys};y={k:b.get(k,0) for k in keys};sx,sy=sum(x.values()),sum(y.values())
            nx,ny=normalize(x),normalize(y)
            for view,target,conditional in [('union',keys,False),('common_locus_mass',keys&common,False),('common_conditional',keys&common,True)]:
                row=score_view(name,view,nx,ny,target,conditional)
                row.update(unit=unit,native_locus_mass_x=sx,native_locus_mass_y=sy,both_positive_locus=sx>0 and sy>0,
                           either_positive_locus=sx>0 or sy>0,normalization='common_mass_within_locus' if conditional else 'all_reported_eligible_mass_within_locus')
                rows.append(row)
    return pd.DataFrame(rows)


def within_locus_bootstrap(frame,n=BOOTSTRAP_REPLICATES,seed=BOOTSTRAP_SEED,resampling_unit='fixed_union_locus',fixed_units=()):
    """Paired locus resampling of macro means; zero-signal loci remain explicit, not perfect matches."""
    sampled=sorted(set(frame.unit)-set(fixed_units));fixed=sorted(set(frame.unit)&set(fixed_units))
    units=sampled+fixed;rng=np.random.default_rng(seed);rows=[];differences=[]
    scope='conditional_saved_assemblies_fixed_off_region_errors' if fixed else 'conditional_saved_assemblies_fixed_union_loci'
    columns=[];raw=[];eligibility=[]
    for (view,method),part in frame.groupby(['view','method']):
        table=part.set_index('unit').reindex(units)
        for endpoint in ['mard','l1_mass_fraction']:
            values=table[endpoint].to_numpy(float)
            eligible=table.either_positive_locus.fillna(False).to_numpy(bool)&np.isfinite(values)
            # An empty common panel has no estimable agreement, even in an expressed locus.
            eligible &= table.n_either_positive.fillna(0).to_numpy(float)>0
            columns.append((view,method,endpoint));raw.append(np.where(eligible,values,0.));eligibility.append(eligible.astype(float))
    if not columns:return pd.DataFrame(),pd.DataFrame()
    matrix=np.array(raw).T;validity=np.array(eligibility).T
    samples=np.full((n,len(columns)),np.nan)
    # At most25 bootstrap weight vectors are resident for a genome-wide union-locus map.
    for start in range(0,n,25):
        stop=min(start+25,n)
        weights=np.column_stack([rng.multinomial(len(sampled),np.full(len(sampled),1/len(sampled)),size=stop-start),np.ones((stop-start,len(fixed)))])
        den=weights@validity
        samples[start:stop]=np.divide(weights@matrix,den,out=np.full_like(den,np.nan),where=den>0)
    values={}
    for index,(view,method,endpoint) in enumerate(columns):
        eligible=validity[:,index].sum();point=matrix[:,index].sum()/eligible if eligible else np.nan
        boot=samples[:,index];finite=boot[np.isfinite(boot)]
        lo,hi=np.percentile(finite,[2.5,97.5]) if len(finite) else (np.nan,np.nan)
        values[view,method,endpoint]=(point,boot)
        rows.append(dict(method=method,view=view,endpoint='macro_'+endpoint,estimate=point,lo=lo,hi=hi,
                         n_loci=len(units),n_either_positive_loci=int(eligible),n_bootstrap=n,seed=seed,
                         n_resampling_units=len(sampled),n_fixed_units=len(fixed),resampling_unit=resampling_unit,
                         interval_scope=scope))
    for view in sorted({v for v,_,_ in columns}):
        for a,b in itertools.combinations(sorted({m for v,m,_ in columns if v==view}),2):
            for endpoint in ['mard','l1_mass_fraction']:
                pa,va=values[view,a,endpoint];pb,vb=values[view,b,endpoint];v=va-vb;v=v[np.isfinite(v)]
                lo,hi=np.percentile(v,[2.5,97.5]) if len(v) else (np.nan,np.nan)
                differences.append(dict(method=a,reference=b,view=view,endpoint='macro_'+endpoint,difference=pa-pb,lo=lo,hi=hi,
                                        n_bootstrap=n,seed=seed,resampling_unit=resampling_unit,interval_scope=scope))
    return pd.DataFrame(rows),pd.DataFrame(differences)


def junction_corroboration(models,annotation,support):
    annotated={(tx.chrom,tx.strand,a[1],b[0]) for tx in annotation.values() for a,b in zip(tx.exons,tx.exons[1:])}
    calls={key:{(tx.chrom,tx.strand,a[1],b[0]) for tx in txs.values() for a,b in zip(tx.exons,tx.exons[1:])} for key,txs in models.items()}
    rows=[]
    for (method,platform),junctions in calls.items():
        other='ont' if platform=='pacbio' else 'pacbio'
        for j in sorted(junctions):
            own=support[platform].get(j,0);cross=support[other].get(j,0)
            rows.append(dict(method=method,platform=platform,chrom=j[0],strand=j[1],donor=j[2],acceptor=j[3],
                annotation_known=j in annotated,own_reads=own,other_reads=cross,other_platform_called=j in calls[method,other],
                own_support_bin='0' if own==0 else '1' if own==1 else '2-4' if own<5 else '5-9' if own<10 else '10+',
                other_at_least1=cross>=1,other_at_least2=cross>=2,other_at_least5=cross>=5))
    detailed=pd.DataFrame(rows)
    if detailed.empty:return detailed,pd.DataFrame()
    summary=detailed.groupby(['method','platform','annotation_known','own_support_bin'],sort=False).agg(
        n_junctions=('donor','size'),fraction_other_at_least1=('other_at_least1','mean'),
        fraction_other_at_least2=('other_at_least2','mean'),fraction_other_at_least5=('other_at_least5','mean'),
        fraction_other_platform_called=('other_platform_called','mean')).reset_index()
    return detailed,summary
