"""Registered gene-region simulation resampling with all-call point estimates and fixed off-region errors."""
import collections
import itertools

import numpy as np
import pandas as pd

from quant_utils import chain_key
from transcript_matching import known_ids,match_transcripts
from revision_validation_metrics import BOOTSTRAP_REPLICATES,BOOTSTRAP_SEED,END_TOLERANCES

OFF_REGION='__off_region_fixed'


def region_assignment(tx,roster):
    candidates=[];distances=[]
    for region in roster:
        if (tx.chrom,tx.strand)!=(region['chrom'],region['strand']):continue
        overlap=sum(max(0,min(end,region['end'])-max(start,region['start'])) for start,end in tx.exons)
        distance=max(region['start']-tx.end,tx.start-region['end'],0)
        distances.append(distance)
        if overlap:candidates.append((overlap,region['simulation_gene_id']))
    chosen=min(candidates,key=lambda pair:(-pair[0],pair[1])) if candidates else (0,OFF_REGION)
    return dict(unit=chosen[1],exon_overlap_bases=chosen[0],n_overlapped_regions=len(candidates),
                distance_to_nearest_same_strand_region=min(distances) if distances else np.nan)


def chain_region_map(models,truth,metadata,roster):
    mapping={chain_key(tx):metadata.loc[tid,'gene'] for tid,tx in truth.items() if chain_key(tx) is not None}
    by_chain=collections.defaultdict(list)
    for model in models.values():
        for tx in model.values():
            if chain_key(tx) is not None:by_chain[chain_key(tx)].append(tx)
    for key,txs in by_chain.items():
        if key in mapping:continue
        # Same-chain models differ only at terminal boundaries; use their exon union once.
        first=txs[0];exons=list(first.exons);exons[0]=(min(tx.start for tx in txs),exons[0][1]);exons[-1]=(exons[-1][0],max(tx.end for tx in txs))
        pooled=type(first)(first.chrom,first.strand,tuple(exons));mapping[key]=region_assignment(pooled,roster)['unit']
    return mapping


def structural_panels(predictions,truth,annotation,metadata,roster,support=None):
    regions=sorted(row['simulation_gene_id'] for row in roster);region_info={r['simulation_gene_id']:r for r in roster}
    if not set(metadata.loc[list(truth),'gene'])<=set(regions):raise ValueError('Truth gene outside registered bootstrap roster')
    truth_unit=metadata.gene.to_dict();known=known_ids(truth,annotation)
    strata={'all':set(truth),'annotation_chain=known':known,'annotation_chain=novel':set(truth)-known}
    for tid in truth:
        row=metadata.loc[tid];region=region_info[row.gene]
        features=dict(annotation_exact=str(row.annotation_exact),origin=row.origin,locus_depth=region['depth'],
                      annotation_regime=region['annotation_regime'],calibration_control=region['calibration_control'],
                      transcript_read_depth='1-9' if row.reads<10 else '10-29' if row.reads<30 else '30-99' if row.reads<100 else '100+')
        if support is not None:
            features.update(generated_full_read='yes' if support.get(tid,{}).get('n_generated_full',0)>0 else 'no',
                            complete_aligned_read='yes' if support.get(tid,{}).get('n_complete_chain_ends50',0)>0 else 'no')
        for field,level in features.items():strata.setdefault(f'{field}={level}',set()).add(tid)
    chain_units=chain_region_map(predictions,truth,metadata,roster)
    rows=[];units=[];truth_rows=[];pred_rows=[]
    for method,pred in predictions.items():
        assigned={tid:region_assignment(tx,roster) for tid,tx in pred.items()}
        for metric,tol in [('intron_chain',None),*[('full',t) for t in END_TOLERANCES],*[('full_including_mono',t) for t in END_TOLERANCES]]:
            p={tid:tx for tid,tx in pred.items() if metric=='full_including_mono' or len(tx.exons)>1}
            t={tid:tx for tid,tx in truth.items() if metric=='full_including_mono' or len(tx.exons)>1}
            matching=match_transcripts(p,t,tol);recovered=set(matching.values());label='unrestricted' if tol is None else tol
            pred_known=known_ids(p,annotation)
            # A TP is one paired event at the true source gene; false calls use frozen geometry.
            fp=collections.Counter(assigned[tid]['unit'] for tid in p if tid not in matching)
            for stratum,target_ids in strata.items():
                target=set(t)&target_ids;hit=target&recovered
                predicted=(set(p) if stratum=='all' else None if metric=='full_including_mono'
                           else pred_known if stratum=='annotation_chain=known' else set(p)-pred_known if stratum=='annotation_chain=novel' else None)
                ntruth=len(target);npred=len(predicted) if predicted is not None else np.nan;tp=len(hit)
                selected_fp=collections.Counter(assigned[tid]['unit'] for tid in predicted if tid not in matching) if predicted is not None else {}
                rows.append(dict(method=method,metric=metric,end_tolerance=label,stratum=stratum,n_truth=ntruth,tp_truth=tp,n_pred=npred,
                    precision=tp/npred if predicted is not None and npred else (0. if predicted is not None else np.nan),
                    recall=tp/ntruth if ntruth else np.nan,f1=2*tp/(npred+ntruth) if predicted is not None and npred+ntruth else np.nan,
                    scope='all_eligible_calls_including_off_region',evaluation_unit='transcript_including_mono_sensitivity' if metric=='full_including_mono' else 'multi_exon_transcript',
                    matching='one_to_one_max_cardinality_min_endpoint_distance'))
                for unit in [*regions,OFF_REGION]:
                    total=sum(truth_unit[tid]==unit for tid in target);ntp=sum(truth_unit[tid]==unit for tid in hit)
                    units.append(dict(method=method,metric=metric,end_tolerance=label,stratum=stratum,unit=unit,
                                      tp=ntp,n_truth=total,n_pred=ntp+selected_fp.get(unit,0) if predicted is not None else np.nan))
            for tid in t:
                truth_rows.append(dict(method=method,metric=metric,end_tolerance=label,transcript=tid,unit=truth_unit[tid],recovered=tid in recovered))
            for tid in p:
                pred_rows.append(dict(method=method,metric=metric,end_tolerance=label,transcript=tid,**assigned[tid],matched=tid in matching,
                                      truth=matching.get(tid,'.'),paired_event_unit=truth_unit[matching[tid]] if tid in matching else assigned[tid]['unit']))
        pc={chain_key(tx) for tx in pred.values() if len(tx.exons)>1};tc={chain_key(tx) for tx in truth.values() if len(tx.exons)>1};hit=pc&tc
        rows.append(dict(method=method,metric='distinct_intron_chain',end_tolerance='unrestricted',stratum='all',n_truth=len(tc),tp_truth=len(hit),n_pred=len(pc),
                         precision=len(hit)/len(pc) if pc else 0.,recall=len(hit)/len(tc) if tc else np.nan,
                         f1=2*len(hit)/(len(pc)+len(tc)) if pc or tc else np.nan,scope='all_calls_including_off_region',matching='set_intersection'))
        for unit in [*regions,OFF_REGION]:
            units.append(dict(method=method,metric='distinct_intron_chain',end_tolerance='unrestricted',stratum='all',unit=unit,
                              tp=sum(chain_units[k]==unit for k in hit),n_truth=sum(chain_units[k]==unit for k in tc),n_pred=sum(chain_units[k]==unit for k in pc)))
    return pd.DataFrame(rows),pd.DataFrame(units),pd.DataFrame(truth_rows),pd.DataFrame(pred_rows),chain_units


def abundance_bootstrap(truth,methods,chain_units,roster,fixed_common,n=BOOTSTRAP_REPLICATES,seed=BOOTSTRAP_SEED,
                        resampling_unit='registered_gene_region'):
    """Recompute global normalizers in every draw; off-region predicted mass remains fixed."""
    genes=sorted(r['simulation_gene_id'] for r in roster);units=genes+[OFF_REGION];index={unit:i for i,unit in enumerate(units)}
    keys=sorted(set(truth).union(*(set(v) for v in methods.values())),key=repr)
    unit_index=np.array([index[chain_units[k]] for k in keys]);y=np.array([truth.get(k,0.) for k in keys])
    rng=np.random.default_rng(seed);weights=np.column_stack([rng.multinomial(len(genes),np.full(len(genes),1/len(genes)),size=n),np.ones(n)])
    weights=np.vstack([np.ones(len(units)),weights]);copies=weights[:,unit_index]
    common=set(truth).intersection(*(set(v) for v in methods.values()))
    panels=[('expressed_global',set(truth),False),('union_global',set(keys),False),('common_global',common,False),
            ('common_conditional',common,True),('fixed_common_global',set(fixed_common),False),('fixed_common_conditional',set(fixed_common),True)]
    rows=[];differences=[];samples={}
    scope='registered_gene_regions_conditional_on_fixed_off_region_mass' if resampling_unit=='registered_gene_region' else 'conditional_saved_assemblies_all_union_loci_including_false_only'
    for method,values in methods.items():
        x=np.array([values.get(k,0.) for k in keys])
        for view,target,conditional in panels:
            take=np.array([k in target for k in keys]);active=take&((x>0)|(y>0))
            sx=copies@(x*take if conditional else x);sy=copies@(y*take if conditional else y)
            xx=np.divide(x[None,:],sx[:,None],out=np.zeros((n+1,len(keys))),where=sx[:,None]>0)
            yy=np.divide(y[None,:],sy[:,None],out=np.zeros((n+1,len(keys))),where=sy[:,None]>0)
            delta=np.abs(xx-yy);relative=np.divide(delta,xx+yy,out=np.zeros_like(delta),where=xx+yy>0)
            denominator=copies@active.astype(float)
            mard=np.divide((copies*relative*active).sum(axis=1),denominator,out=np.full(n+1,np.nan),where=denominator>0)
            l1=(copies*delta*take).sum(axis=1)
            for endpoint,values in [('mard',mard),('l1_mass_fraction',l1)]:
                finite=values[1:][np.isfinite(values[1:])];lo,hi=np.percentile(finite,[2.5,97.5]) if len(finite) else (np.nan,np.nan)
                rows.append(dict(method=method,view=view,endpoint=endpoint,estimate=values[0],lo=lo,hi=hi,n_bootstrap=n,seed=seed,n_regions=len(genes),
                    off_region_native_mass=float(x[unit_index==len(genes)].sum()),resampling_unit=resampling_unit,interval_scope=scope))
                samples[method,view,endpoint]=values
    for first,second in itertools.combinations(sorted(methods),2):
        for view,_,_ in panels:
            for endpoint in ['mard','l1_mass_fraction']:
                v=samples[first,view,endpoint]-samples[second,view,endpoint];finite=v[1:][np.isfinite(v[1:])]
                lo,hi=np.percentile(finite,[2.5,97.5]) if len(finite) else (np.nan,np.nan)
                differences.append(dict(method=first,reference=second,view=view,endpoint=endpoint,difference=v[0],lo=lo,hi=hi,n_bootstrap=n,seed=seed,n_regions=len(genes),
                    resampling_unit=resampling_unit,interval_scope=scope))
    return pd.DataFrame(rows),pd.DataFrame(differences)
