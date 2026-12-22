"""Structural SIRV recovery across saved Bambu NDR reruns.

Tool-specific transcript IDs do not define novelty. Both full-transcript and multi-exon chain
views retain transcript multiplicity and report the supplied annotation's structural novelty.
The withheld denominator includes every omitted variant eligible for the declared view.
"""
import argparse
from pathlib import Path
import re
import pandas as pd
from sirv_discovery_pr import ROOT,inputs,score_withheld
from transcript_matching import known_ids,load_transcripts,match_transcripts


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=ROOT)
    ap.add_argument("--end-tol",type=int,default=50)
    ap.add_argument("--annotation-end-tol",type=int,default=50)
    ap.add_argument("--out",default="../reports/sirv_ndr.tsv")
    a=ap.parse_args()
    truth,held=inputs(a.root)
    rows=[]
    for ds in ("pacbio","ont"):
        for regime in ("complete","insufficient","overannotated"):
            annotation=load_transcripts(a.root/f"data/sirv/ann/{regime}.gtf")
            for d in sorted((a.root/f"data/sirv/run/{ds}/{regime}/baselines").glob("bambu*")):
                gtf=d/"bambu.expressed.gtf"
                if not gtf.exists():
                    continue
                m=re.search(r"bambu_ndr([\d.]+)$",d.name)
                pred=load_transcripts(gtf)
                for chain in (False,True):
                    p={t:tx for t,tx in pred.items() if not chain or len(tx.exons)>1}
                    t={tid:tx for tid,tx in truth.items() if not chain or len(tx.exons)>1}
                    hit=len(match_transcripts(p,t,None if chain else a.end_tol))
                    row=dict(dataset=ds,regime=regime,ndr=float(m.group(1)) if m else None,setting_kind="assembler_ndr_rerun",
                             metric="intron_chain" if chain else "full",n_reported=len(p),n_truth=len(t),tp=hit,
                             precision=hit/max(len(p),1),recall=hit/max(len(t),1),f1=2*hit/(len(p)+len(t)) if p or t else 0.,
                             n_novel=len(set(p)-known_ids(p,annotation,None if chain else a.annotation_end_tol)),input_gtf=str(gtf),
                             end_tolerance=None if chain else a.end_tol,annotation_end_tolerance=None if chain else a.annotation_end_tol)
                    if regime=="insufficient":
                        h=score_withheld(p,truth,annotation,held,a.end_tol,a.annotation_end_tol,chain)
                        row.update(withheld_recovered=h["recovered"],withheld_total=h["withheld_total"],
                                   withheld_recovered_among_all_calls=h["withheld_recovered_among_all_calls"],
                                   withheld_indistinguishable_from_annotation=h["withheld_indistinguishable_from_annotation"])
                    rows.append(row)
    out=pd.DataFrame(rows).sort_values(["dataset","regime","metric","ndr"],na_position="first")
    out.to_csv(a.out,sep="\t",index=False,float_format="%.6f")
    print(out.to_string(index=False))


if __name__=="__main__":
    main()
