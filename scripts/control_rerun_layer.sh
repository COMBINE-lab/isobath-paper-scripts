#!/bin/bash
# Re-run only the identification layer (solve-loci) on the existing control loci (decoy, sparsify)
# with the current binary/defaults, then re-evaluate. Usage: control_rerun_layer.sh <tag> [args]
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
TAG=$1; shift || true
GT=data/lrgasp/human_simulation/ground_truth; ANN_DECOY=$ROOT/data/refs/annotation.decoy.gtf
while pgrep -x isobath > /dev/null || pgrep -f "^(uv |[^ ]*python[0-9.]* )[^|]*gate1b_report\.py" > /dev/null; do sleep 30; done
for CTRL in ${CONTROLS:-decoy sparsify}; do for DS in ${DATASETS:-ont pacbio}; do
  D=experiments/controls/$CTRL/$DS; P=$D/layer_$TAG
  SRC=$D/${LOCI_DIR:-oracle}; [ -d $SRC/oracle ] && SRC=$SRC/oracle
  [ -s $SRC/loci.jsonl ] || { echo "skip $CTRL $DS"; continue; }
  rm -rf $P && mkdir -p $P/oracle $P/eval
  ln -s $(realpath --relative-to=$P/oracle $SRC/loci.jsonl) $P/oracle/loci.jsonl
  cp $SRC/loci.stats.tsv $SRC/truthcheck.tsv $P/oracle/
  ln -s ../truth_support.tsv $P/truth_support.tsv; ln -s ../baselines $P/baselines
  [ -e $D/targets.txt ] && ln -s ../targets.txt $P/targets.txt
  [ -e $D/truth_remaining.txt ] && ln -s ../truth_remaining.txt $P/truth_remaining.txt
  echo "=== $CTRL $DS layer_$TAG $(date -Is) args: $*"
  RUST_LOG=info ${ISOBATH:-$CARGO_TARGET_DIR/release/isobath} solve-loci --loci $P/oracle/loci.jsonl --out $P/oracle/solve ${SOLVE_ARGS:---lambda 8 --guided-factors 0} "$@" 2>&1 | grep -oE "identification layer.*|end-confirmation ratio.*" | cut -c1-300
  if [ $CTRL = decoy ]; then
    (cd python && uv run python gate1b_report.py --exp ../$P --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz --annotation $ANN_DECOY --baselines stringtie3=baselines/stringtie3/stringtie3.gtf bambu=baselines/bambu/bambu.expressed.gtf > ../$P/eval/report.log 2>&1) || echo "eval failed"
    PREDS="stringtie3=../$D/baselines/stringtie3/stringtie3.gtf bambu=../$D/baselines/bambu/bambu.expressed.gtf"
    for g in $P/oracle/solve.lambda*.g0*.gtf; do PREDS="$PREDS oracle-$(basename $g .gtf | sed s/solve.//)=../$g"; done
    (cd python && uv run python decoy_calibration.py --identify ../$P/oracle/solve.identify.tsv --panel ../$P/eval/panel_all.tsv --kinds ../data/refs/decoy_ids.tsv --out ../$P/eval/decoy_calibration.tsv 2>&1 | grep -v Warning | tail -2)
    (cd python && uv run python control_report.py --targets-gtf $ANN_DECOY --target-ids <(cut -f1 ../data/refs/decoy_ids.tsv | tail -n +2) --kinds ../data/refs/decoy_ids.tsv --pred $PREDS --regions ../$P/eval/panel_heldout.tsv --out ../$P/eval/decoy_rates.tsv 2>&1 | grep -v Warning)
  else
    (cd python && uv run python gate1b_report.py --exp ../$P --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz --truth-subset ../$D/truth_remaining.txt --baselines stringtie3=baselines/stringtie3/stringtie3.gtf bambu=baselines/bambu/bambu.expressed.gtf > ../$P/eval/report.log 2>&1) || echo "eval failed"
    PREDS="stringtie3=../$D/baselines/stringtie3/stringtie3.gtf bambu=../$D/baselines/bambu/bambu.expressed.gtf"
    for g in $P/oracle/solve.lambda*.g0*.gtf; do PREDS="$PREDS oracle-$(basename $g .gtf | sed s/solve.//)=../$g"; done
    (cd python && uv run python control_report.py --targets-gtf ../$GT/truth_expressed.gtf --target-ids ../$D/targets.txt --pred $PREDS --regions ../$P/eval/panel_heldout.tsv --out ../$P/eval/depleted_rates.tsv 2>&1 | grep -v Warning)
  fi
done; done
echo "all done $(date -Is)"
