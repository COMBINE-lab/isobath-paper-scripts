#!/bin/bash
# FLAIR 3 (transcriptome module, takes a genome-aligned BAM) in Mode A, annotation-guided.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027
BAM=$ROOT/data/lrgasp/human_simulation/aln/human.ONT.sim.splice_ub.bam
GENOME=$ROOT/data/refs/GRCh38.primary_assembly.genome.fa
OUT=$ROOT/experiments/gate_minus1B/ont/baselines
ANN=$ROOT/experiments/gate_minus1B/pacbio/baselines/annotation.gtf
mkdir -p $OUT/flair
exec 9>$OUT/flair/.lock; flock -n 9 || { echo 'flair already running'; exit 0; }
log() { echo "[$(date -Is)] $*" | tee -a $OUT/runlog.txt; }
if [ ! -s $OUT/flair/flair.isoforms.gtf ]; then
  log "flair $(flair --version 2>&1 | tail -1) start"
  cd $OUT/flair
  /usr/bin/time -v flair transcriptome -b $BAM -g $GENOME -f $ANN -t ${THREADS:-32} -o $OUT/flair/flair 2> $OUT/flair/time.log
  log "flair done"
fi
