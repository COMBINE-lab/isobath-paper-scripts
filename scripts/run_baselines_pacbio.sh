#!/bin/bash
# Mode A baselines on the LRGASP human PacBio common BAM with the GENCODE v38 basic annotation.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027
BAM=$ROOT/data/lrgasp/human_simulation/aln/human.PacBio.sim.splice_hq_ub.bam
GTF=$ROOT/data/refs/gencode.v38.basic.annotation.gtf.gz
GENOME=$ROOT/data/refs/GRCh38.primary_assembly.genome.fa
OUT=$ROOT/experiments/gate_minus1B/pacbio/baselines
mkdir -p $OUT
exec 9>$OUT/.lock; flock -n 9 || { echo 'baselines already running'; exit 0; }
THREADS=${THREADS:-32}
if [ ! -s $GENOME ]; then zcat /scratch1/mci-recomb2027/refs/gencode_v50/GRCh38.primary_assembly.genome.fa.gz > $GENOME; samtools faidx $GENOME; fi
if [ ! -s $OUT/annotation.gtf ]; then zcat $GTF > $OUT/annotation.gtf; fi

log() { echo "[$(date -Is)] $*" | tee -a $OUT/runlog.txt; }

# StringTie 3 long-read mode, annotation-guided.
if [ ! -s $OUT/stringtie3/stringtie3.gtf ]; then
  mkdir -p $OUT/stringtie3
  log "stringtie $(stringtie --version) start"
  /usr/bin/time -v stringtie -L -p $THREADS -G $OUT/annotation.gtf -o $OUT/stringtie3/stringtie3.gtf $BAM 2> $OUT/stringtie3/time.log
  log "stringtie done"
fi

# IsoQuant, PacBio CCS, annotation-guided (default model construction).
if [ ! -s $OUT/isoquant/OUT/OUT.transcript_models.gtf ]; then
  mkdir -p $OUT/isoquant
  log "isoquant $(isoquant --version 2>&1 | head -1) start"
  /usr/bin/time -v isoquant --reference $GENOME --genedb $OUT/annotation.gtf --complete_genedb --bam $BAM \
      --data_type pacbio_ccs --threads $THREADS -o $OUT/isoquant 2> $OUT/isoquant/time.log
  log "isoquant done"
fi
log "all done"
