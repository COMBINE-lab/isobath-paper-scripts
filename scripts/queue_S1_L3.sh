#!/bin/bash
cd /scratch1/txp-discovery-recomb2027
source env/env.sh
DATASETS="ont pacbio" bash scripts/run_layer_version.sh S1 --lambda 8,16,32,64 --guided-factors 0 --noise-model span-k > experiments/gate_minus1B/layer_S1.log 2>&1
ISOBATH=$CARGO_TARGET_DIR/staging/isobath.l3 bash scripts/l3_builder_ablation.sh L3a --min-terminal-overlap 5 --end-splice-tol 10 --clip-site-tol 10 > experiments/gate_minus1B/builder_L3a.log 2>&1
ISOBATH=$CARGO_TARGET_DIR/staging/isobath.l3 bash scripts/l3_builder_ablation.sh L3b --min-terminal-overlap 5 --clip-site-tol 10 > experiments/gate_minus1B/builder_L3b.log 2>&1
echo "queue S1_L3 done $(date -Is)" >> experiments/gate_minus1B/layer_S1.log
