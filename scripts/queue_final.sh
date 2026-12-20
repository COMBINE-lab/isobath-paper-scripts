#!/bin/bash
# Final configuration end to end: C1 builder loci, span-k measure, identification layer,
# column generation above the path cap with the dev-selected over-cap penalty scale.
cd /scratch1/txp-discovery-recomb2027
source env/env.sh
while pgrep -x isobath > /dev/null; do sleep 60; done
LOCI_DIR=builder_L3b DATASETS=pacbio bash scripts/run_layer_version.sh FIN \
  --lambda 128,256,512 --guided-factors 0 --noise-model span-k --solver auto --over-cap-lambda-scale 1 \
  > experiments/gate_minus1B/layer_FIN_pacbio.log 2>&1
LOCI_DIR=builder_L3b DATASETS=ont bash scripts/run_layer_version.sh FIN \
  --lambda 128,256,512 --guided-factors 0 --noise-model span-k --solver auto --over-cap-lambda-scale 8 \
  > experiments/gate_minus1B/layer_FIN_ont.log 2>&1
# Gate -1C under the final configuration (PacBio: scale 1).
bash scripts/gate_minus1C_c1.sh FIN --lambda 128,256 --noise-model span-k --solver auto --over-cap-lambda-scale 1 \
  > experiments/gate_minus1C/layer_FIN.log 2>&1
# Controls (sparsification) under the final configuration.
CONTROLS=sparsify LOCI_DIR=builder_L3b SOLVE_ARGS="--lambda 256 --guided-factors 0 --noise-model span-k --solver auto" \
  bash scripts/control_rerun_layer.sh FIN > experiments/controls/layer_FIN.log 2>&1
echo "queue FINAL done $(date -Is)" >> experiments/gate_minus1B/layer_FIN_ont.log
