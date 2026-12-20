#!/bin/bash
# Nonparametric truncation kernel versus the fitted exponential, everything else the final config.
cd /scratch1/txp-discovery-recomb2027
source env/env.sh
while pgrep -x isobath > /dev/null; do sleep 60; done
TX=$CARGO_TARGET_DIR/staging/release/isobath
ISOBATH=$TX LOCI_DIR=builder_L3b DATASETS=pacbio bash scripts/run_layer_version2.sh K1 \
  --lambda 128,256,512 --guided-factors 0 --noise-model span-k --solver auto --over-cap-lambda-scale 1 --trunc-kernel hist \
  > experiments/gate_minus1B/layer_K1_pacbio.log 2>&1
ISOBATH=$TX LOCI_DIR=builder_L3b DATASETS=ont bash scripts/run_layer_version2.sh K1 \
  --lambda 128,256,512 --guided-factors 0 --noise-model span-k --solver auto --over-cap-lambda-scale 8 --trunc-kernel hist \
  > experiments/gate_minus1B/layer_K1_ont.log 2>&1
echo "queue K1 done $(date -Is)" >> experiments/gate_minus1B/layer_K1_ont.log
