#!/bin/bash
# Sequential queue: main L1 run, ablations, Gate -1C layer.
cd /scratch1/txp-discovery-recomb2027
bash scripts/run_layer_version.sh L1 --lambda 2,8 --guided-factors 0 --identify-noise span-k > experiments/gate_minus1B/layer_L1.log 2>&1
{
DATASETS=ont bash scripts/run_layer_version.sh L1classes --lambda 8 --guided-factors 0 --identify-noise classes
DATASETS=ont bash scripts/run_layer_version.sh L1span --lambda 8 --guided-factors 0 --identify-noise span
bash scripts/run_layer_version.sh L1noconfirm --lambda 8 --guided-factors 0 --identify-noise span-k --end-confirm none
bash scripts/run_layer_version.sh L1nomin --lambda 8 --guided-factors 0 --identify-noise span-k --min-unique 0
DATASETS=ont bash scripts/run_layer_version.sh L1ebic --lambda 8 --guided-factors 0 --identify-noise span-k --identify-delta ebic
} > experiments/gate_minus1B/layer_L1_ablations.log 2>&1
bash scripts/gate_minus1C_layer.sh L1 --lambda 2,8 --guided-factors 0 --identify-noise span-k > experiments/gate_minus1C/layer_L1.log 2>&1
echo "queue done $(date -Is)" >> experiments/gate_minus1B/layer_L1.log
