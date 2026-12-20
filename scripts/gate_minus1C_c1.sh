#!/bin/bash
# Gate -1C under the C1 configuration: rebuild the loci of the three stressed BAMs with the current
# builder defaults, solve with the current solver defaults, evaluate targets.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
TAG=${1:-C1}; shift || true
GT=data/lrgasp/human_simulation/ground_truth; GENOME=data/refs/GRCh38.primary_assembly.genome.fa
GTF=data/refs/gencode.v38.basic.annotation.gtf.gz; TX=$CARGO_TARGET_DIR/release/isobath
E=experiments/gate_minus1C/pacbio
while pgrep -x isobath > /dev/null; do sleep 30; done
for name in nofl trunc_deg trunc_heavy; do
  D=$E/$name; P=$D/layer_$TAG
  [ -s $D/reads.bam ] || { echo "skip $name"; continue; }
  rm -rf $P && mkdir -p $P/oracle $P/eval
  ln -s ../truth_support.tsv $P/truth_support.tsv; ln -s ../baselines $P/baselines; ln -s ../targets.txt $P/targets.txt
  echo "=== $name layer_$TAG $(date -Is)"
  RUST_LOG=info $TX build-loci --bam $D/reads.bam --gtf $GTF --genome $GENOME --out $P/oracle/loci.jsonl --stats $P/oracle/loci.stats.tsv 2>&1 | grep -oE "built [0-9]+ loci.*"
  $TX check-truth --loci $P/oracle/loci.jsonl --truth-gtf $GT/truth_expressed.gtf --out $P/oracle/truthcheck.tsv
  RUST_LOG=info $TX solve-loci --loci $P/oracle/loci.jsonl --out $P/oracle/solve --guided-factors 0 "$@" 2>&1 | grep -oE "identification layer.*" | cut -c1-200
  (cd python && uv run python gate1b_report.py --exp ../$P --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz > ../$P/eval/report.log 2>&1) || echo "eval failed"
  (cd python && uv run python - <<PY 2>&1 | grep -v Warning
import pandas as pd
pd.set_option("display.width",250)
P="../$P"
targets=set(l.strip() for l in open(f"{P}/targets.txt") if l.strip())
pt=pd.read_csv(f"{P}/eval/eval_heldout.per_truth.tsv",sep="\t")
pt["target"]=pt.transcript.isin(targets); pt["novel"]=pt.transcript.str.startswith("ENSMUST")
t=pt[pt.target].groupby(["method","novel"]).recovered_ic.mean().unstack().round(3)
t.columns=["target_known_recall","target_novel_recall"]
s=pd.read_csv(f"{P}/eval/summary.tsv",sep="\t"); s=s[(s.split=="heldout")&(s.metric=="intron_chain")].set_index("method")[["precision","recall","f1","prec_known","prec_novel"]]
print("== $name heldout"); print(t.join(s).sort_values("f1",ascending=False).round(3).head(12).to_string())
PY
  )
done
echo "all done $(date -Is)"
