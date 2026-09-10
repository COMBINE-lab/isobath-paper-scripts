#!/bin/bash
# Second queue: waits for the L1 queue, then the positional-admissible configuration, then controls.
cd /scratch1/txp-discovery-recomb2027
until grep -q "^queue done" experiments/gate_minus1B/layer_L1.log 2>/dev/null; do sleep 120; done
bash scripts/run_layer_version.sh L1pos --lambda 8 --guided-factors 0 --min-unique 0 --end-confirm none > experiments/gate_minus1B/layer_L1pos.log 2>&1
bash scripts/control_decoy.sh > experiments/controls/decoy/run.log 2>&1
bash scripts/control_sparsify.sh > experiments/controls/sparsify/run.log 2>&1
echo "queue2 done $(date -Is)" >> experiments/gate_minus1B/layer_L1pos.log
