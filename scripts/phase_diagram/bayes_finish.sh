#!/bin/bash
# Final driver: after base aggregate (auto_finish) AND bayes solves are done, score the bayes reps
# (append to the base rows.jsonl), run the bayes-aware aggregate, and collect p_hat/FL.
ROOT=/scratch1/txp-discovery-recomb2027
PD=$ROOT/cache/revision_r3/phase_diagram
PIS="0 0.1 0.25 0.5 0.9"
until grep -q "AUTO_FINISH COMPLETE" $PD/logs/auto_finish.log 2>/dev/null; do sleep 30; done
echo "base aggregate done"
until [ "$(ls $PD/marlin/T*/E*/solve_bayes_p*/DONE 2>/dev/null | wc -l)" -ge 60 ]; do sleep 15; done
echo "bayes solves done: $(ls $PD/marlin/T*/E*/solve_bayes_p*/DONE 2>/dev/null | wc -l)/60"
source $ROOT/env/env.sh 2>/dev/null
cd $ROOT/python
for T in T0 T1 T2; do for E in E0 E10 E25 E50; do
  OUT=$PD/scores/${T}_${E}
  for PI in $PIS; do
    REP=$PD/marlin/$T/$E/solve_bayes_p${PI}/solve.lambda64.g0-rep.gtf
    [ -f "$REP" ] && uv run --no-sync python $PD/scripts/score_pd.py --pred $REP --tag marlin_bayes_p${PI} --T $T --E $E --outdir $OUT >/dev/null
  done
done; done
echo "bayes scored"
uv run --no-sync python $PD/scripts/aggregate.py >/dev/null
uv run --no-sync python $PD/scripts/aggregate_bayes.py >/dev/null
uv run --no-sync python $PD/scripts/collect_phat.py >/dev/null
echo "BAYES_FINISH COMPLETE"
