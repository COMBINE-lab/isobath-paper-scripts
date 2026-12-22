#!/bin/bash
# Run one phase-diagram Marlin cell: 2 builds (G_ra, G_leg) then 3 solves (ra, legacy, ont).
# Usage: marlin_cell.sh T E
set -e
T=$1; E=$2
cd /scratch1/txp-discovery-recomb2027/python
R="uv run --no-sync python ../cache/revision_r3/phase_diagram/scripts/run_marlin_pd.py"
$R build --T $T --E $E --anchor ra &
$R build --T $T --E $E --anchor legacy &
wait
$R solve --T $T --E $E --arm ra &
$R solve --T $T --E $E --arm legacy &
$R solve --T $T --E $E --arm ont &
wait
echo "CELL $T/$E MARLIN DONE"
