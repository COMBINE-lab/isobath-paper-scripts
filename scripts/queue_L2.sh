#!/bin/bash
cd /scratch1/txp-discovery-recomb2027
DATASETS="pacbio ont" bash scripts/run_layer_version.sh L2 --lambda 2,8 --guided-factors 0 > experiments/gate_minus1B/layer_L2.log 2>&1
bash scripts/gate_minus1C_layer.sh L2 --lambda 2,8 --guided-factors 0 > experiments/gate_minus1C/layer_L2.log 2>&1
bash scripts/control_rerun_layer.sh L2 > experiments/controls/layer_L2.log 2>&1
DATASETS="ont pacbio" bash scripts/run_layer_version.sh S1 --lambda 8,16,32,64 --guided-factors 0 --noise-model span-k > experiments/gate_minus1B/layer_S1.log 2>&1
echo "queue done $(date -Is)" >> experiments/gate_minus1B/layer_L2.log
