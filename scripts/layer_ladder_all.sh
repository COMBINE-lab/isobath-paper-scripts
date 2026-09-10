#!/bin/bash
# Ablation ladder across all layer_<tag> runs present for a dataset (held-out panel, intron chain).
# Usage: layer_ladder_all.sh <ont|pacbio> [lambda] [prior]
source /scratch1/txp-discovery-recomb2027/env/env.sh
cd /scratch1/txp-discovery-recomb2027/python
DS=$1; LAM=${2:-8}; PRIOR=${3:-g0}; E=../experiments/gate_minus1B/$DS
ROWS=("bambu=eval_v14:bambu" "stringtie3=eval_v14:stringtie3" "v14 search=eval_v14:oracle-lambda$LAM.$PRIOR")
for d in $E/layer_*/eval; do
  [ -s $d/summary.tsv ] || continue
  tag=$(basename $(dirname $d)); tag=${tag#layer_}
  ROWS+=("$tag search=layer_$tag/eval:oracle-lambda$LAM.$PRIOR" "$tag id=layer_$tag/eval:oracle-lambda$LAM.$PRIOR-id" "$tag rep=layer_$tag/eval:oracle-lambda$LAM.$PRIOR-rep" "$tag fam=layer_$tag/eval:oracle-lambda$LAM.$PRIOR-fam")
done
uv run python layer_ladder.py --exp $E --rows "${ROWS[@]}" --out $E/ladder_lambda$LAM.$PRIOR.tsv 2>&1 | grep -v Warning
