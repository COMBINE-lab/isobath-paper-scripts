#!/bin/bash
# Bambu's default NDR calibration does not apply on SIRV: it needs at least 50 read classes
# in each label group to fit its precision curve, and SIRV has seven genes. It falls back to
# NDR = 1 - model score and recommends a threshold that admits nothing, so Bambu reports zero
# novel transcripts in every regime. To compare like with like against our lambda sweep, run
# Bambu at explicit NDR values instead of letting it choose one.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
S=data/sirv; SIRV=$S/SIRV_Set4_Norm_Sequences_20210507
FA=$SIRV/SIRV_isoforms_multi-fasta_20210507.fasta
for DS in ${DATASETS:-pacbio ont}; do
  BAM=$S/aln/$DS.sirv.bam
  [ -s $BAM ] || continue
  for REGIME in complete insufficient overannotated; do
    ANN=$ROOT/$S/ann/$REGIME.gtf
    for NDR in 0.1 0.3 0.5 0.7 0.9 1.0; do
      D=$S/run/$DS/$REGIME/baselines/bambu_ndr$NDR
      [ -s $D/bambu.expressed.gtf ] && continue
      mkdir -p $D
      echo "=== bambu $DS $REGIME NDR=$NDR $(date -Is)"
      $ROOT/env/mm/bambu/bin/Rscript - <<R > $D/bambu.log 2>&1 || { echo "  failed"; continue; }
suppressMessages(library(bambu))
ann <- prepareAnnotations("$ANN")
se <- bambu(reads = "$ROOT/$BAM", annotations = ann, genome = "$ROOT/$FA", ncore = 8,
            NDR = $NDR, discovery = TRUE, quant = TRUE, verbose = FALSE)
writeBambuOutput(se, path = "$ROOT/$D")
R
      [ -s $D/counts_transcript.txt ] && (cd python && uv run python bambu_filter.py ../$D) || true
    done
  done
done
echo "all done $(date -Is)"
