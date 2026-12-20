#!/bin/bash
# Run the identification layer on the frozen v14 loci (no locus rebuild) for PacBio and ONT and
# evaluate on the Gate -1B panels. Outputs under experiments/gate_minus1B/<ds>/layer_<tag>/.
# Usage: [DATASETS="ont pacbio"] [LOCI_DIR=oracle_v14] run_layer_version.sh <tag> [solve-loci args...]
# LOCI_DIR names the per-dataset directory (under experiments/gate_minus1B/<ds>/) whose oracle/loci.jsonl
# (or loci.jsonl) is solved; default = the frozen v14 loci.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
TAG=$1; shift || true
while pgrep -x isobath > /dev/null || pgrep -f "^(uv |[^ ]*python[0-9.]* )[^|]*gate1b_report\.py" > /dev/null; do sleep 30; done
GT=data/lrgasp/human_simulation/ground_truth
for DS in ${DATASETS:-ont pacbio}; do
  E=experiments/gate_minus1B/$DS; P=$E/layer_$TAG
  rm -rf $P && mkdir -p $P/oracle $P/eval
  SRC=$E/${LOCI_DIR:-oracle_v14}; [ -d $SRC/oracle ] && SRC=$SRC/oracle
  ln -s $(realpath --relative-to=$P/oracle $SRC/loci.jsonl) $P/oracle/loci.jsonl
  cp $SRC/loci.stats.tsv $SRC/truthcheck.tsv $P/oracle/
  ln -s ../truth_support.tsv $P/truth_support.tsv; ln -s ../baselines $P/baselines
  echo "=== $DS layer_$TAG $(date -Is) args: $*"
  RUST_LOG=info ${ISOBATH:-$CARGO_TARGET_DIR/release/isobath} solve-loci --loci $P/oracle/loci.jsonl --out $P/oracle/solve "$@" 2>&1 | grep -oE "end model.*|background weight.*|identification layer.*" | cut -c1-300
  for f in $P/oracle/solve.lambda8.*.gtf; do echo "$(basename $f) $(grep -c $'\ttranscript\t' $f)"; done
  (cd python && uv run python gate1b_report.py --exp ../$P --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz > ../$P/eval/report.log 2>&1; uv run python - <<PY
import pandas as pd
pd.set_option("display.width",250)
E="../$P/eval"
s=pd.read_csv(f"{E}/summary.tsv",sep="\t")
d=s[(s.split=="heldout")&(s.metric=="intron_chain")][["method","n_pred","precision","recall","f1","n_known_calls","prec_known","recall_known","n_novel_calls","prec_novel","recall_novel"]].sort_values("f1",ascending=False)
print("== $DS heldout / intron_chain"); print(d.round(3).to_string(index=False))
st=pd.read_csv(f"{E}/strata.tsv",sep="\t")
print(st[(st.split=="heldout")].pivot_table(index="method",columns="stratum",values="recall_ic").round(3).to_string())
PY
  )
done
echo "all done $(date -Is)"
