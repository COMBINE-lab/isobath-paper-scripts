#!/bin/bash
# LRAA (source install, v0.17.7) in Mode A on the LRGASP human PacBio common BAM, annotation-guided.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027
BAM=$ROOT/data/lrgasp/human_simulation/aln/human.ONT.sim.splice_ub.bam
GENOME=$ROOT/data/refs/GRCh38.primary_assembly.genome.fa
OUT=$ROOT/experiments/gate_minus1B/ont/baselines
ANN=$ROOT/experiments/gate_minus1B/pacbio/baselines/annotation.gtf
mkdir -p $OUT/lraa
exec 9>$OUT/lraa/.lock; flock -n 9 || { echo 'lraa already running'; exit 0; }
export PATH=$ROOT/env/lraa-venv/bin:$PATH
LRAA=$ROOT/env/LongReadAlignmentAssembler/LRAA
log() { echo "[$(date -Is)] $*" | tee -a $OUT/runlog.txt; }
if [ ! -s $OUT/lraa/lraa.gtf ]; then
  log "LRAA $($LRAA --version 2>&1 | tail -1) start"
  cd $OUT/lraa
  /usr/bin/time -v $LRAA --genome $GENOME --bam $BAM --gtf $ANN \
      --num_parallel_contigs ${LRAA_PAR:-8} --num_threads_per_worker ${LRAA_THR:-4} -o $OUT/lraa/lraa 2> $OUT/lraa/time.log
  log "LRAA done"
fi
