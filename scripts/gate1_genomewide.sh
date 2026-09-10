#!/bin/bash
# Whole-transcriptome evaluation (no locus panel restriction) of the current configuration with and
# without column generation above the path cap, against all baselines.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT/python
GT=../data/lrgasp/human_simulation/ground_truth; ANN=../experiments/gate_minus1B/pacbio/baselines/annotation.gtf
for DS in ont pacbio; do
  E=../experiments/gate_minus1B/$DS; C=$E/layer_C1; G=$E/layer_FIN
  PREDS="bambu=$E/baselines/bambu/bambu.expressed.gtf stringtie3=$E/baselines/stringtie3/stringtie3.gtf isoquant=$E/baselines/isoquant/OUT/OUT.transcript_models.gtf lraa=$E/baselines/lraa/lraa.gtf"
  for t in id rep fam; do
    [ -s $C/oracle/solve.lambda256.g0-$t.gtf ] && PREDS="$PREDS enumerate-$t=$C/oracle/solve.lambda256.g0-$t.gtf"
    [ -s $G/oracle/solve.lambda256.g0-$t.gtf ] && PREDS="$PREDS colgen-$t=$G/oracle/solve.lambda256.g0-$t.gtf"
  done
  echo "=== $DS genome-wide $(date -Is)"
  uv run python eval_gtf.py --truth $GT/truth_expressed.gtf --annotation $ANN --pred $PREDS --support $E/truth_support.tsv --out $E/eval_genomewide_FIN.tsv 2>&1 | grep -v Warning | grep -E "method|intron_chain" | cut -c1-210
done
echo "all done $(date -Is)"
