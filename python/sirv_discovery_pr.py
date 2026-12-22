"""SIRV withheld-transcript discovery with explicit matching and operating-point provenance.

Full transcript recovery uses one-to-one chrom/strand/chain matching with endpoint tolerance;
all withheld IDs, including monoexons and alternate ends, remain in its denominator. Annotation
novelty is structural, never inferred from tool-specific IDs. Some withheld structures may be
indistinguishable from retained annotation at the declared tolerance; their number is reported.
Marlin theta filters here are posthoc filters of saved calls, not refitted operating points.
"""
import argparse
import glob
from pathlib import Path
import re

import pandas as pd

from transcript_matching import known_ids, load_transcripts, match_transcripts

ROOT = Path("/scratch1/txp-discovery-recomb2027")


def transcript_attributes(path):
    attrs={}
    with open(path) as handle:
        for line in handle:
            a=line.rstrip("\n").split("\t")
            if len(a)==9 and a[2]=="transcript":
                values=dict(re.findall(r'(\w+)\s+"([^"]*)"',a[8]))
                if "transcript_id" in values:
                    attrs[values["transcript_id"]]=values
    return attrs


def score_withheld(pred,truth,annotation,held,end_tol=50,annotation_end_tol=50,chain_only=False):
    retained={tid:tx for tid,tx in pred.items() if not chain_only or len(tx.exons)>1}
    target={tid:tx for tid,tx in truth.items() if tid in held and (not chain_only or len(tx.exons)>1)}
    known=known_ids(retained,annotation,None if chain_only else annotation_end_tol)
    novel={tid:tx for tid,tx in retained.items() if tid not in known}
    matches=match_transcripts(novel,target,None if chain_only else end_tol)
    allmatches=match_transcripts(retained,truth,None if chain_only else end_tol)
    recovered_all=len(set(allmatches.values())&set(target))
    count=len(matches)
    return dict(metric="intron_chain" if chain_only else "full",n_novel=len(novel),recovered=count,withheld_total=len(target),
                withheld_recovered_among_all_calls=recovered_all,
                withheld_indistinguishable_from_annotation=len(known_ids(target,annotation,None if chain_only else annotation_end_tol)),
                precision=count/max(len(novel),1),recall=count/max(len(target),1),
                f1=2*count/(len(novel)+len(target)) if novel or target else 0.0,
                end_tolerance=None if chain_only else end_tol,annotation_end_tolerance=None if chain_only else annotation_end_tol,
                evaluation_unit="multi_exon_transcript" if chain_only else "transcript_including_mono")


def inputs(root):
    truth=load_transcripts(root/"data/sirv/SIRV_Set4_Norm_Sequences_20210507/SIRV_isoforms_multi-fasta-annotation_C_20210507.gtf")
    held=set((root/"data/sirv/ann/withheld_ids.txt").read_text().split())
    if held-set(truth):
        raise ValueError(f"withheld IDs absent from truth: {sorted(held-set(truth))}")
    return truth,held


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=ROOT)
    ap.add_argument("--end-tol",type=int,default=50)
    ap.add_argument("--annotation-end-tol",type=int,default=50)
    ap.add_argument("--out",default="../reports/sirv_discovery_pr.tsv")
    a=ap.parse_args()
    truth,held=inputs(a.root)
    annotation=load_transcripts(a.root/"data/sirv/ann/insufficient.gtf")
    complete=load_transcripts(a.root/"data/sirv/ann/complete.gtf")
    rows=[]
    def add(ds,method,setting,kind,gtf,pred,complete_pred=None):
        for chain_only in (False,True):
            row=score_withheld(pred,truth,annotation,held,a.end_tol,a.annotation_end_tol,chain_only)
            row.update(dataset=ds,method=method,setting=setting,setting_kind=kind,input_gtf=str(gtf))
            if complete_pred is not None:
                cp={t:tx for t,tx in complete_pred.items() if not chain_only or len(tx.exons)>1}
                row["complete_regime_annotation_novel_calls"]=len(set(cp)-known_ids(cp,complete,None if chain_only else a.annotation_end_tol))
                row["complete_regime_unmatched_truth_calls"]=len(cp)-len(match_transcripts(cp,truth,None if chain_only else a.end_tol))
            rows.append(row)
    for ds in ("pacbio","ont"):
        base=a.root/"data/sirv/run"/ds
        for d in sorted((base/"insufficient/baselines").glob("bambu*")):
            gtf=d/"bambu.expressed.gtf"
            if not gtf.exists():
                continue
            ndr=re.search(r"bambu_ndr([\d.]+)$",d.name)
            cg=base/"complete/baselines"/d.name/"bambu.expressed.gtf"
            add(ds,"bambu","NDR "+ndr.group(1) if ndr else "NDR default","assembler_ndr_rerun",gtf,
                load_transcripts(gtf),load_transcripts(cg) if cg.exists() else None)
        pg=base/"insufficient/oracle/solve.lambda256.g0-rep.gtf"
        cg=base/"complete/oracle/solve.lambda256.g0-rep.gtf"
        pred,attrs=load_transcripts(pg),transcript_attributes(pg)
        cp,ca=load_transcripts(cg),transcript_attributes(cg)
        for th in (0.,.01,.02,.05,.10):
            # Preserve known calls; threshold only structurally novel calls.
            known=known_ids(pred,annotation,a.annotation_end_tol)
            cknown=known_ids(cp,complete,a.annotation_end_tol)
            filtered={t:tx for t,tx in pred.items() if t in known or float(attrs.get(t,{}).get("theta","nan"))>=th}
            cfiltered={t:tx for t,tx in cp.items() if t in cknown or float(ca.get(t,{}).get("theta","nan"))>=th}
            add(ds,"ours",f"theta >= {th}","posthoc_saved_assembly_filter",pg,filtered,cfiltered)
    out=pd.DataFrame(rows)
    out.to_csv(a.out,sep="\t",index=False,float_format="%.6f")
    print(out.to_string(index=False))


if __name__=="__main__":
    main()
