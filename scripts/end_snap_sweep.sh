#!/bin/bash
# A read-end cluster within `end-snap-tol` of an annotated transcript end is discarded and the
# annotated coordinate used instead. That is right when the annotation names the end the sample
# actually uses, and wrong when a novel isoform starts a little way from an annotated start: 87% of
# the novel 5' ends we report incorrectly have a true end within 50 bp of an annotated one, and 84%
# of the time the coordinate we emit instead is that annotated end. This sweeps the tolerance.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
M=$CARGO_TARGET_DIR/release/isobath
BAM=$ROOT/data/lrgasp/human_simulation/aln/human.PacBio.sim.splice_hq_ub.bam
ANN=$ROOT/experiments/gate_minus1B/pacbio/baselines/annotation.gtf
FA=$ROOT/data/refs/GRCh38.primary_assembly.genome.fa
B=$ROOT/cache/endsnap; mkdir -p $B
for T in 50 20 10 5; do
  d=$B/t$T; mkdir -p $d
  [ -s $d/solve.lambda256.g0-rep.gtf ] && continue
  $M build-loci --bam $BAM --gtf $ANN --genome $FA --min-terminal-overlap 5 --clip-site-tol 10 \
    --end-snap-tol $T --out $d/loci.jsonl --stats $d/loci.stats.tsv > $d/log 2>&1
  $M solve-loci --loci $d/loci.jsonl --out $d/solve --lambda 256 --guided-factors 0 --noise-model span-k \
    --solver auto --over-cap-lambda-scale 1 --novel-min-theta 0.01 >> $d/log 2>&1
  echo "end_snap_tol=$T done $(date -Is)"
done
echo SNAP_DONE
