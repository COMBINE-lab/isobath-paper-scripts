#!/bin/bash
# Standard analysis of one identification-layer run: ladder vs v14 and tools, diagnostics, coverage.
# Usage: layer_analyze.sh <ont|pacbio> <tag> [lambda] [prior]
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT/python
DS=$1; TAG=$2; LAM=${3:-8}; PRIOR=${4:-g0}
E=../experiments/gate_minus1B/$DS; P=$E/layer_$TAG; GT=../data/lrgasp/human_simulation/ground_truth
echo "##### $DS layer_$TAG lambda$LAM $PRIOR ($(date -Is))"
cat $P/oracle/solve.identify.txt | tr '\n' ' '; echo
uv run python layer_ladder.py --exp $E --rows "bambu=layer_$TAG/eval:bambu" "stringtie3=layer_$TAG/eval:stringtie3" "isoquant=layer_$TAG/eval:isoquant" "lraa=layer_$TAG/eval:lraa" \
  "v14 search=eval_v14:oracle-lambda$LAM.$PRIOR" "$TAG search=layer_$TAG/eval:oracle-lambda$LAM.$PRIOR" \
  "$TAG id=layer_$TAG/eval:oracle-lambda$LAM.$PRIOR-id" "$TAG rep=layer_$TAG/eval:oracle-lambda$LAM.$PRIOR-rep" "$TAG fam=layer_$TAG/eval:oracle-lambda$LAM.$PRIOR-fam" \
  "$TAG free id=layer_$TAG/eval:oracle-lambda$LAM.free-id" "$TAG free rep=layer_$TAG/eval:oracle-lambda$LAM.free-rep" 2>&1 | grep -v Warning
echo "--- genome-wide (all loci, oracle over-cap = annotated-only)"
uv run python - <<PY 2>&1 | grep -v Warning
import pandas as pd
pd.set_option("display.width",250)
g=pd.read_csv("$P/eval/eval_genomewide.tsv",sep="\t"); g=g[g.metric=="intron_chain"]
print(g[["method","n_pred","precision","recall","f1","prec_known","recall_known","n_novel_calls","prec_novel","recall_novel"]].round(3).to_string(index=False))
PY
echo "--- diagnostics"
uv run python layer_diag.py --identify $P/oracle/solve.identify.tsv --truthcheck $P/oracle/truthcheck.tsv --per-truth $P/eval/eval_heldout.per_truth.tsv --panel $P/eval/panel_heldout.tsv --lambda $LAM --prior $PRIOR --method oracle-lambda$LAM.$PRIOR-id 2>&1 | grep -v Warning
echo "--- interval coverage (held-out panel)"
uv run python interval_coverage.py --identify $P/oracle/solve.identify.tsv --truthcheck $P/oracle/truthcheck.tsv --counts $GT/hs_GENCODE38.basic_annotation.counts.tsv.gz --panel $P/eval/panel_heldout.tsv --out $P/eval/coverage.tsv 2>&1 | grep -v Warning
