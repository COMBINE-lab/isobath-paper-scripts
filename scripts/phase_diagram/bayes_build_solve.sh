#!/bin/bash
# Bayes build (12 cells) + solve (12 x 5 pi), NO scoring (scoring deferred until base scorer done).
ROOT=/scratch1/txp-discovery-recomb2027
PD=$ROOT/cache/revision_r3/phase_diagram
BIN=$ROOT/experiments/revision_r3/builds/r3dev_19_bayesend/marlin
PIS="0 0.1 0.25 0.5 0.9"
source $ROOT/env/env.sh 2>/dev/null
cd $ROOT/python
R="uv run --no-sync python $PD/scripts/run_marlin_bayes.py"
# builds, up to 4 parallel
for T in T0 T1 T2; do for E in E0 E10 E25 E50; do
  $R build --T $T --E $E --bin $BIN &
  while [ "$(jobs -r | wc -l)" -ge 4 ]; do wait -n; done
done; done
wait
echo "BAYES BUILDS DONE"
# solves, up to 6 parallel
for T in T0 T1 T2; do for E in E0 E10 E25 E50; do for PI in $PIS; do
  $R solve --T $T --E $E --pi $PI --bin $BIN &
  while [ "$(jobs -r | wc -l)" -ge 6 ]; do wait -n; done
done; done; done
wait
echo "BAYES SOLVES DONE"
