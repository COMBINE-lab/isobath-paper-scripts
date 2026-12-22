#!/bin/bash
# SINGLE-COMMAND bayes sweep for the phase diagram, to run once the r3dev_19 bayes binary exists.
#   bash bayes_sweep.sh [BAYES_BIN]
# Default BAYES_BIN = experiments/revision_r3/builds/r3dev_19_bayesend/marlin
# For all 12 cells (T0-T2 x E0/E10/E25/E50) it builds one bayes graph and solves the prior grid
# pi in {0, 0.1, 0.25, 0.5, 0.9}; pi=E per cell is a relabel of the grid (E0->0, E10->0.1,
# E25->0.25, E50->0.5, all already in the grid). It then scores every bayes rep with the frozen
# chr1-8 scorer and re-aggregates including the bayes arms.
set -e
ROOT=/scratch1/txp-discovery-recomb2027
PD=$ROOT/cache/revision_r3/phase_diagram
BIN=${1:-$ROOT/experiments/revision_r3/builds/r3dev_19_bayesend/marlin}
PIS="0 0.1 0.25 0.5 0.9"
declare -A EPI=( [E0]=0 [E10]=0.1 [E25]=0.25 [E50]=0.5 )
source $ROOT/env/env.sh 2>/dev/null
cd $ROOT/python
echo "bayes binary: $BIN  sha256: $(sha256sum $BIN | cut -d' ' -f1)"
# 1) build bayes graphs (12 cells)
for T in T0 T1 T2; do for E in E0 E10 E25 E50; do
  uv run --no-sync python $PD/scripts/run_marlin_bayes.py build --T $T --E $E --bin $BIN
done; done
# 2) solve the pi grid (12 x 5 = 60)
for T in T0 T1 T2; do for E in E0 E10 E25 E50; do for PI in $PIS; do
  uv run --no-sync python $PD/scripts/run_marlin_bayes.py solve --T $T --E $E --pi $PI --bin $BIN
done; done; done
# 3) score every bayes rep into the per-cell rows.jsonl (tags marlin_bayes_p<pi>; pi=E flagged)
for T in T0 T1 T2; do for E in E0 E10 E25 E50; do
  OUT=$PD/scores/${T}_${E}
  for PI in $PIS; do
    REP=$PD/marlin/$T/$E/solve_bayes_p${PI}/solve.lambda64.g0-rep.gtf
    [ -f "$REP" ] && uv run --no-sync python $PD/scripts/score_pd.py --pred $REP --tag marlin_bayes_p${PI} --T $T --E $E --outdir $OUT >/dev/null
  done
  echo "SCORED BAYES $T/$E  (pi=E is p${EPI[$E]})"
done; done
# 4) re-aggregate (bayes-aware)
uv run --no-sync python $PD/scripts/aggregate_bayes.py
echo "BAYES SWEEP COMPLETE"
