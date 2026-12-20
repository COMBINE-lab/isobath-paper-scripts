#!/bin/bash
# Whole-transcriptome run on the real WTC11 libraries, ours and every baseline, on identical
# alignments and the same unmodified GENCODE v38 basic annotation.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
W=data/wtc11; ANN=$ROOT/$W/annotation.gtf; FA=$ROOT/data/refs/GRCh38.primary_assembly.genome.fa
TX=$CARGO_TARGET_DIR/release/isobath
THREADS=${THREADS:-32}

for DS in ${DATASETS:-pacbio ont}; do
  BAM=$ROOT/$W/aln/$DS.bam
  D=$W/run/$DS; mkdir -p $D/oracle $D/baselines
  SCALE=$([ $DS = ont ] && echo 8 || echo 1)
  echo "=== $DS $(date -Is)"
  if [ ! -s $D/oracle/loci.jsonl ]; then
    RUST_LOG=info $TX build-loci --bam $BAM --gtf $ANN --genome $FA \
      --min-terminal-overlap 5 --clip-site-tol 10 \
      --out $D/oracle/loci.jsonl --stats $D/oracle/loci.stats.tsv 2>&1 | tail -3
  fi
  if [ ! -s $D/oracle/solve.identify.tsv ]; then
    RUST_LOG=info $TX solve-loci --loci $D/oracle/loci.jsonl --out $D/oracle/solve \
      --lambda 128,256,512 --guided-factors 0 --noise-model span-k --solver auto \
      --over-cap-lambda-scale $SCALE --novel-min-theta 0.01 2>&1 | tail -2
  fi
  if [ ! -s $D/baselines/stringtie3.gtf ]; then
    stringtie -L -p $THREADS -G $ANN -o $D/baselines/stringtie3.gtf $BAM 2> $D/baselines/stringtie3.log
  fi
  if [ ! -s $D/baselines/isoquant/OUT/OUT.transcript_models.gtf ]; then
    isoquant --reference $FA --genedb $ANN --complete_genedb --bam $BAM \
      --data_type $([ $DS = ont ] && echo nanopore || echo pacbio_ccs) --threads $THREADS \
      -o $D/baselines/isoquant > $D/baselines/isoquant.log 2>&1 || echo "isoquant failed"
  fi
  if [ ! -s $D/baselines/bambu/bambu.expressed.gtf ]; then
    mkdir -p $D/baselines/bambu
    $ROOT/env/mm/bambu/bin/Rscript - <<R > $D/baselines/bambu.log 2>&1 || echo "bambu failed"
suppressMessages(library(bambu))
ann <- prepareAnnotations("$ANN")
se <- bambu(reads = "$BAM", annotations = ann, genome = "$FA", ncore = 8, discovery = TRUE, quant = TRUE, verbose = FALSE)
writeBambuOutput(se, path = "$ROOT/$D/baselines/bambu")
R
    [ -s $D/baselines/bambu/counts_transcript.txt ] && (cd python && uv run python bambu_filter.py ../$D/baselines/bambu) || true
  fi
done
echo "all done $(date -Is)"
