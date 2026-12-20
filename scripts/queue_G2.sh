#!/bin/bash
# Over-cap stratum: is the novel-call precision there a penalty question? Sweep λ with colgen.
cd /scratch1/txp-discovery-recomb2027
source env/env.sh
while pgrep -x isobath > /dev/null; do sleep 60; done
ISOBATH=$CARGO_TARGET_DIR/staging/release/isobath LOCI_DIR=builder_L3b DATASETS="ont pacbio" \
  bash scripts/run_layer_version2.sh G2 --lambda 512,1024,2048 --guided-factors 0 --noise-model span-k --solver auto \
  > experiments/gate_minus1B/layer_G2.log 2>&1
echo "queue G2 done $(date -Is)" >> experiments/gate_minus1B/layer_G2.log
