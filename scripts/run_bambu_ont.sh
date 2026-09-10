#!/bin/bash
# Bambu (Bioconductor) in Mode A on the LRGASP human PacBio common BAM, annotation-guided.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027
BAM=$ROOT/data/lrgasp/human_simulation/aln/human.ONT.sim.splice_ub.bam
GENOME=$ROOT/data/refs/GRCh38.primary_assembly.genome.fa
OUT=$ROOT/experiments/gate_minus1B/ont/baselines
ANN=$ROOT/experiments/gate_minus1B/pacbio/baselines/annotation.gtf
mkdir -p $OUT/bambu
exec 9>$OUT/bambu/.lock; flock -n 9 || { echo 'bambu already running'; exit 0; }
log() { echo "[$(date -Is)] $*" | tee -a $OUT/runlog.txt; }
if [ ! -s $OUT/bambu/extended_annotations.gtf ]; then
  log "bambu start"
  /usr/bin/time -v $ROOT/env/mm/bambu/bin/Rscript - <<EOF 2> $OUT/bambu/time.log
suppressMessages(library(bambu))
cat("bambu", as.character(packageVersion("bambu")), "\n")
ann <- prepareAnnotations("$ANN")
se <- bambu(reads = "$BAM", annotations = ann, genome = "$GENOME", ncore = ${THREADS:-16}, discovery = TRUE, quant = TRUE, verbose = FALSE)
writeBambuOutput(se, path = "$OUT/bambu")
EOF
  log "bambu done"
fi
