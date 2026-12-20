#!/bin/bash
# Gate 1 end-to-end: solve the C1 loci with --solver auto (column generation above the path cap)
# and evaluate, against the same loci solved with the enumerate-only default.
cd /scratch1/txp-discovery-recomb2027
source env/env.sh
while pgrep -x isobath > /dev/null; do sleep 60; done
ISOBATH=$CARGO_TARGET_DIR/staging/release/isobath LOCI_DIR=builder_L3b DATASETS="pacbio ont" \
  bash scripts/run_layer_version2.sh G1 --lambda 256 --guided-factors 0 --noise-model span-k --solver auto \
  > experiments/gate_minus1B/layer_G1.log 2>&1
echo "queue G1 done $(date -Is)" >> experiments/gate_minus1B/layer_G1.log
