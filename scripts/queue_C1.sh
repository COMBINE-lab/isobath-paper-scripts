#!/bin/bash
# Combined candidate C1: L3b loci + span-k search (λ 128/256/512) + identification layer;
# main panels, then the sparsification control on the L3b depleted-BAM loci.
cd /scratch1/txp-discovery-recomb2027
source env/env.sh
LOCI_DIR=builder_L3b DATASETS="pacbio ont" bash scripts/run_layer_version.sh C1 --lambda 128,256,512 --guided-factors 0 --noise-model span-k > experiments/gate_minus1B/layer_C1.log 2>&1
CONTROLS=sparsify LOCI_DIR=builder_L3b SOLVE_ARGS="--lambda 128,256,512 --guided-factors 0 --noise-model span-k" bash scripts/control_rerun_layer.sh C1 > experiments/controls/layer_C1.log 2>&1
echo "queue C1 done $(date -Is)" >> experiments/gate_minus1B/layer_C1.log
