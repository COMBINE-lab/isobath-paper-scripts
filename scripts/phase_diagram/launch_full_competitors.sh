#!/bin/bash
# Wait for the T0/E0 competitor batch to finish, then run all 36 competitor jobs at max-parallel 4
# (the runner skips DONE jobs). Guarantees <=4 concurrent competitor runs overall.
PD=/scratch1/txp-discovery-recomb2027/cache/revision_r3/phase_diagram
until [ -f "$PD/competitors/T0/E0/isoquant/DONE" ] || [ -f "$PD/competitors/T0/E0/isoquant/FAILED" ]; do sleep 15; done
source /scratch1/txp-discovery-recomb2027/env/env.sh 2>/dev/null
cd /scratch1/txp-discovery-recomb2027/python
uv run --no-sync python $PD/scripts/run_competitors_pd.py --spec $PD/logs/spec_all.json --max-parallel 4
