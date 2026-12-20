#!/bin/bash
# Read-share identification route, thresholds calibrated on the read-depletion control
# (ONT 0.78, PacBio 0.20 at a 20% null pass rate).
cd /scratch1/txp-discovery-recomb2027
source env/env.sh
while pgrep -x isobath > /dev/null; do sleep 60; done
TX=$CARGO_TARGET_DIR/staging/release/isobath
ISOBATH=$TX LOCI_DIR=builder_L3b DATASETS=pacbio bash scripts/run_layer_version2.sh SH \
  --lambda 256 --guided-factors 0 --noise-model span-k --solver auto --over-cap-lambda-scale 1 --identify-min-share 0.20 \
  > experiments/gate_minus1B/layer_SH_pacbio.log 2>&1
ISOBATH=$TX LOCI_DIR=builder_L3b DATASETS=ont bash scripts/run_layer_version2.sh SH \
  --lambda 256 --guided-factors 0 --noise-model span-k --solver auto --over-cap-lambda-scale 8 --identify-min-share 0.78 \
  > experiments/gate_minus1B/layer_SH_ont.log 2>&1
# The same rule on the depletion control, to report its measured false-report rate.
CONTROLS=sparsify LOCI_DIR=builder_L3b SOLVE_ARGS="--lambda 256 --guided-factors 0 --noise-model span-k --solver auto --identify-min-share 0.78" \
  DATASETS=ont bash scripts/control_rerun_layer.sh SH > experiments/controls/layer_SH.log 2>&1
echo "queue SH done $(date -Is)" >> experiments/gate_minus1B/layer_SH_ont.log
