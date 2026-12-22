#!/usr/bin/env python3
"""Part C scorer: frozen full-50 scorer (eval_gtf.py, --end-tol 50, unchanged) against the chr1-8
truth. Same invocation as cache/revision_r3/hybrid_oracle/score_one.py (w00 level: complete
annotation, no withheld/discovery stratum), TRUTH restricted to chr1-8. Novel/known classification
uses the CONSTANT complete unjittered chr1-8 annotation.

Emits full-50 F1/P/R, known_recall, novel_recall, distinct_intron_chain F1, intron_chain F1, calls,
tp. Appends one JSON row to <outdir>/rows.jsonl.

Usage: score_pd.py --pred GTF --tag TAG --T T0 --E E0 --outdir DIR
"""
import argparse, json, subprocess, sys
from pathlib import Path
import pandas as pd

ROOT = Path('/scratch1/txp-discovery-recomb2027')
PY = ROOT / 'python'
PD = ROOT / 'cache/revision_r3/phase_diagram'
TRUTH = PD / 'truth/truth_expressed_chr1-8.gtf'
ANNOT = PD / 'annotations/annotation_chr1-8.gtf'   # constant complete annotation (novel definition)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--pred', required=True)
    ap.add_argument('--tag', required=True)
    ap.add_argument('--T', required=True)
    ap.add_argument('--E', required=True)
    ap.add_argument('--outdir', required=True)
    a = ap.parse_args()
    outdir = Path(a.outdir).resolve(); outdir.mkdir(parents=True, exist_ok=True)
    method = a.tag
    struct = outdir / f'{a.tag}.structure.tsv'
    cmd = ['uv', 'run', '--no-sync', 'python', 'eval_gtf.py',
           '--truth', str(TRUTH), '--annotation', str(ANNOT), '--end-tol', '50',
           '--pred', f'{method}={a.pred}', '--per-pred', '--out', str(struct)]
    r = subprocess.run(cmd, cwd=PY, capture_output=True, text=True)
    if r.returncode != 0:
        sys.stderr.write(r.stdout + r.stderr); raise SystemExit(f'eval_gtf failed for {a.tag}')
    s = pd.read_csv(struct, sep='\t'); s = s[s.method == method]
    def row(metric):
        sub = s[s.metric == metric]; return sub.iloc[0] if len(sub) else None
    full = row('full'); ic = row('intron_chain'); dic = row('distinct_intron_chain')
    out = dict(tag=a.tag, T=a.T, E=a.E,
               full_f1=float(full.f1), full_p=float(full.precision), full_r=float(full.recall),
               calls=int(full.n_pred), tp=int(full.tp_pred),
               known_recall=float(full.recall_known), novel_recall=float(full.recall_novel),
               n_known_truth=int(full.n_known_truth), n_novel_truth=int(full.n_novel_truth),
               ic_f1=float(ic.f1), dic_f1=float(dic.f1), dic_p=float(dic.precision), dic_r=float(dic.recall),
               n_truth=int(full.n_truth), pred=str(a.pred))
    (outdir / 'rows.jsonl').open('a').write(json.dumps(out) + '\n')
    print(json.dumps(out, indent=1))

if __name__ == '__main__':
    main()
