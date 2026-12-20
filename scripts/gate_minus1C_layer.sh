#!/bin/bash
# Identification layer on the existing Gate -1C loci (partial-read stress, PacBio), all conditions.
# Usage: gate_minus1C_layer.sh <tag> [solve-loci args...]; outputs in <cond>/layer_<tag>/.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
TAG=$1; shift || true
GT=data/lrgasp/human_simulation/ground_truth
E=experiments/gate_minus1C/pacbio
while pgrep -x isobath > /dev/null || pgrep -f "^(uv |[^ ]*python[0-9.]* )[^|]*gate1b_report\.py" > /dev/null; do sleep 30; done
for name in nofl trunc_deg trunc_heavy; do
  D=$E/$name; P=$D/layer_$TAG
  [ -s $D/oracle/loci.jsonl ] || { echo "skip $name"; continue; }
  rm -rf $P && mkdir -p $P/oracle $P/eval
  ln -s ../../oracle/loci.jsonl $P/oracle/loci.jsonl
  cp $D/oracle/loci.stats.tsv $D/oracle/truthcheck.tsv $P/oracle/
  ln -s ../truth_support.tsv $P/truth_support.tsv; ln -s ../baselines $P/baselines; ln -s ../targets.txt $P/targets.txt
  echo "=== $name layer_$TAG $(date -Is) args: $*"
  RUST_LOG=info $CARGO_TARGET_DIR/release/isobath solve-loci --loci $P/oracle/loci.jsonl --out $P/oracle/solve "$@" 2>&1 | grep -oE "end model.*|background weight.*|identification layer.*" | cut -c1-300
  (cd python && uv run python gate1b_report.py --exp ../$P --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz > ../$P/eval/report.log 2>&1) || echo "$name: evaluation failed"
  (cd python && uv run python - <<PY
import pandas as pd
pd.set_option("display.width",250)
P="../$P"
targets=set(l.strip() for l in open(f"{P}/targets.txt") if l.strip())
pt=pd.read_csv(f"{P}/eval/eval_heldout.per_truth.tsv",sep="\t")
pt["target"]=pt.transcript.isin(targets); pt["novel"]=pt.transcript.str.startswith("ENSMUST")
t=pt[pt.target].groupby(["method","novel"]).recovered_ic.mean().unstack().round(3)
t.columns=["target_known_recall","target_novel_recall"]
s=pd.read_csv(f"{P}/eval/summary.tsv",sep="\t"); s=s[(s.split=="heldout")&(s.metric=="intron_chain")].set_index("method")[["precision","recall","f1","prec_known","prec_novel"]]
print("== $name heldout"); print(t.join(s).sort_values("f1",ascending=False).round(3).to_string())
PY
  )
done
echo "all done $(date -Is)"
