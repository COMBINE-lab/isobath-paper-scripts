#!/bin/bash
# Score all six predictions for one cell (3 Marlin arms + 3 competitors) into scores/<T>_<E>/rows.jsonl
# Usage: score_cell.sh T E
set -e
T=$1; E=$2
ROOT=/scratch1/txp-discovery-recomb2027
PD=$ROOT/cache/revision_r3/phase_diagram
OUT=$PD/scores/${T}_${E}
rm -f $OUT/rows.jsonl
cd $ROOT/python
S="uv run --no-sync python $PD/scripts/score_pd.py"
for arm in ra legacy ont; do
  P=$PD/marlin/$T/$E/solve_$arm/solve.lambda64.g0-rep.gtf
  $S --pred $P --tag marlin_$arm --T $T --E $E --outdir $OUT >/dev/null
done
for m in stringtie3 bambu isoquant; do
  D=$PD/competitors/$T/$E/$m/DONE
  if [ -f "$D" ]; then
    if [ "$m" = "isoquant" ]; then
      # re-resolve the COMBINED model robustly (shallowest OUT.transcript_models.gtf)
      P=$(find $PD/competitors/$T/$E/isoquant -name 'OUT.transcript_models.gtf' 2>/dev/null | awk '{print length, $0}' | sort -n | head -1 | cut -d' ' -f2-)
    else
      P=$(python3 -c "import json;print(json.load(open('$D'))['pred'])")
    fi
    $S --pred $P --tag $m --T $T --E $E --outdir $OUT >/dev/null
  else
    echo "MISSING competitor $T/$E/$m"
  fi
done
echo "SCORED $T/$E"
