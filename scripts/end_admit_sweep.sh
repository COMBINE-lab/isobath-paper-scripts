#!/bin/bash
# Where do wrong transcript ends come from?
#
# Measured on the PacBio simulation, 98% of the novel transcripts whose 5' end we report incorrectly
# have a true end that is not a segment boundary at all: the read-end cluster there never became an
# admissible transcript end, so the model was never offered the right answer. A cluster is admitted
# only if it carries at least `min-start-reads` reads and at least `min-start-frac` of the largest
# cluster in the locus, and the relative test is the one that fails for a modest isoform sharing a
# locus with a dominant one. This sweeps both and measures the cost, since admitting more ends
# enlarges the path space and risks false ends.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
M=$CARGO_TARGET_DIR/release/isobath
BAM=$ROOT/data/lrgasp/human_simulation/aln/human.PacBio.sim.splice_hq_ub.bam
ANN=$ROOT/experiments/gate_minus1B/pacbio/baselines/annotation.gtf
FA=$ROOT/data/refs/GRCh38.primary_assembly.genome.fa
B=$ROOT/cache/endadmit; mkdir -p $B
for cfg in "0.05 5" "0.02 3" "0.01 3" "0.005 2"; do
  set -- $cfg; FRAC=$1; READS=$2
  d=$B/f${FRAC}_r${READS}; mkdir -p $d
  [ -s $d/solve.lambda256.g0-rep.gtf ] && continue
  $M build-loci --bam $BAM --gtf $ANN --genome $FA --min-terminal-overlap 5 --clip-site-tol 10 \
    --min-start-frac $FRAC --min-end-frac $FRAC --min-start-reads $READS --min-end-reads $READS \
    --out $d/loci.jsonl --stats $d/loci.stats.tsv > $d/log 2>&1
  $M solve-loci --loci $d/loci.jsonl --out $d/solve --lambda 256 --guided-factors 0 --noise-model span-k \
    --solver auto --over-cap-lambda-scale 1 --novel-min-theta 0.01 >> $d/log 2>&1
  echo "frac=$FRAC reads=$READS done $(date -Is)"
done
echo ADMIT_DONE
