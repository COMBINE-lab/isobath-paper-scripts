#!/bin/bash
# Is there a case for preferring annotated transcript ends?
#
# A penalty on novel ends is equivalent to a bonus for annotated ones. Raising it must improve end
# accuracy measured against the simulator, whose truth transcripts are annotation entries, so their
# true ends are the annotated ends. The question is what it does on real data, where the annotation's
# end for a transcript is not necessarily the end used in the sample. This sweeps the penalty and
# measures both.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
M=$CARGO_TARGET_DIR/release/isobath
B=$ROOT/cache/lambda_end; mkdir -p $B
SIM=$ROOT/experiments/gate_minus1B/pacbio/layer_FIN/oracle/loci.jsonl
REAL=$ROOT/experiments/benchmark/pacbio/loci.jsonl
for LE in 0 0.5 1 2 4; do
  for ds in sim real; do
    d=$B/$ds/le$LE; mkdir -p $d
    loci=$([ $ds = sim ] && echo $SIM || echo $REAL)
    [ -s $d/solve.lambda256.g0-rep.gtf ] && continue
    $M solve-loci --loci $loci --out $d/solve --lambda 256 --guided-factors 0 --noise-model span-k \
      --solver auto --over-cap-lambda-scale 1 --novel-min-theta 0.01 --lambda-end $LE > $d/log 2>&1
    echo "$ds lambda_end=$LE done $(date -Is)"
  done
done
echo SWEEP_DONE
