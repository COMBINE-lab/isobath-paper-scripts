#!/bin/bash
cd /scratch1/txp-discovery-recomb2027
source env/env.sh
until grep -q "^all done" experiments/gate_minus1B/builder_L3b.log 2>/dev/null; do sleep 120; done
DATASETS="pacbio ont" bash scripts/run_layer_version.sh S2 --lambda 128,256,512 --guided-factors 0 --noise-model span-k > experiments/gate_minus1B/layer_S2.log 2>&1
echo "queue S2 done $(date -Is)" >> experiments/gate_minus1B/layer_S2.log
