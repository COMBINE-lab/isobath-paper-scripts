#!/bin/bash
# Re-evaluate the sparsification control against the truth minus the read-depleted isoforms
# (which are no longer expressed in the data); depleted isoforms that are reported count as false.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
GT=data/lrgasp/human_simulation/ground_truth
for DS in ${DATASETS:-ont pacbio}; do
  D=experiments/controls/sparsify/$DS
  grep -v -F -x -f $D/targets.txt $GT/expressed_ids.txt > $D/truth_remaining.txt
  echo "$DS: truth remaining $(wc -l < $D/truth_remaining.txt) of $(wc -l < $GT/expressed_ids.txt)"
  (cd python && uv run python gate1b_report.py --exp ../$D --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz --truth-subset ../$D/truth_remaining.txt --baselines stringtie3=baselines/stringtie3/stringtie3.gtf bambu=baselines/bambu/bambu.expressed.gtf > ../$D/eval/report_remaining.log 2>&1)
done
echo "all done $(date -Is)"
