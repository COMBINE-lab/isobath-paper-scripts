#!/bin/bash
# Gate 1 §4.1: pricing oracle vs exhaustive enumeration on real loci, both datasets.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
TX=${ISOBATH:-$CARGO_TARGET_DIR/staging/release/isobath}
mkdir -p experiments/gate1
for DS in ${DATASETS:-pacbio ont}; do
  L=experiments/gate_minus1B/$DS/layer_C1/oracle/loci.jsonl
  echo "=== $DS $(date -Is)"
  RAYON_NUM_THREADS=${THREADS:-24} RUST_LOG=info $TX check-pricing --loci $L --out experiments/gate1/pricing_check_$DS.tsv --n ${N:-150} 2>&1 | grep -E "checks|MISMATCH|checking"
done
echo "all done $(date -Is)"
