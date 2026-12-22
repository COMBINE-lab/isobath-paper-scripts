#!/bin/bash
# Wait for all competitors + all Marlin solves, then score all 12 cells and aggregate.
PD=/scratch1/txp-discovery-recomb2027/cache/revision_r3/phase_diagram
# 1) competitors: 36 DONE markers
count_done(){ ls $PD/competitors/T*/E*/*/DONE 2>/dev/null | wc -l; }
until grep -q "ALL COMPETITOR JOBS FINISHED" $PD/logs/comp_all.log 2>/dev/null; do sleep 60; done
echo "competitors finished: $(count_done)/36 DONE"
# 2) marlin solves: 36 (3 T x 4 E x 3 arms)
count_solve(){ ls $PD/marlin/T*/E*/solve_*/DONE 2>/dev/null | wc -l; }
until [ "$(count_solve)" -ge 36 ]; do sleep 20; done
echo "marlin solves: $(count_solve)/36 DONE"
# 3) score all 12 cells
for T in T0 T1 T2; do for E in E0 E10 E25 E50; do
  bash $PD/scripts/score_cell.sh $T $E
done; done
# 4) aggregate
cd /scratch1/txp-discovery-recomb2027/python
uv run --no-sync python $PD/scripts/aggregate.py
echo "AUTO_FINISH COMPLETE"
