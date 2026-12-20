#!/bin/bash
# Gate -1B-lite on LRGASP human ONT: truth support, loci, oracle, StringTie3 + IsoQuant, evaluation.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027
BAM=$ROOT/data/lrgasp/human_simulation/aln/human.ONT.sim.splice_ub.bam
GT=$ROOT/data/lrgasp/human_simulation/ground_truth
GTF=$ROOT/data/refs/gencode.v38.basic.annotation.gtf.gz
GENOME=$ROOT/data/refs/GRCh38.primary_assembly.genome.fa
ANN=$ROOT/experiments/gate_minus1B/pacbio/baselines/annotation.gtf
E=$ROOT/experiments/gate_minus1B/ont
mkdir -p $E/oracle $E/eval $E/baselines
TX=$CARGO_TARGET_DIR/release/isobath
THREADS=${THREADS:-32}
log() { echo "[$(date -Is)] $*" | tee -a $E/runlog.txt; }

if [ ! -s $E/aln_truth_check.txt ]; then
  (cd $ROOT/python && uv run python aln_truth_check.py --bam $BAM --truth-gtf $GT/truth_expressed.gtf --read-to-isoform $GT/ONT.simulated.read_to_isoform.tsv.gz --max-reads 300000 > $E/aln_truth_check.txt)
  cat $E/aln_truth_check.txt
fi
if [ ! -s $E/truth_support.tsv ]; then
  log "truth_support start"
  (cd $ROOT/python && uv run python truth_support.py --bam $BAM --truth-gtf $GT/truth_expressed.gtf --read-to-isoform $GT/ONT.simulated.read_to_isoform.tsv.gz --out $E/truth_support.tsv)
  log "truth_support done"
fi
if [ ! -s $E/oracle/solve.paths.tsv ]; then
  log "oracle start"
  RUST_LOG=info $TX build-loci --bam $BAM --gtf $GTF --genome $GENOME --out $E/oracle/loci.jsonl --stats $E/oracle/loci.stats.tsv 2>&1 | tee -a $E/runlog.txt
  $TX check-truth --loci $E/oracle/loci.jsonl --truth-gtf $GT/truth_expressed.gtf --out $E/oracle/truthcheck.tsv
  RUST_LOG=info $TX solve-loci --loci $E/oracle/loci.jsonl --out $E/oracle/solve --lambda 0.5,1,2,4,8 --export-problems 100 --noise-model empirical --noise-eps 0.02 --lambda-junction 1.0 2>&1 | tee -a $E/runlog.txt
  log "oracle done"
fi
if [ ! -s $E/baselines/stringtie3/stringtie3.gtf ]; then
  mkdir -p $E/baselines/stringtie3; log "stringtie3 start"
  /usr/bin/time -v stringtie -L -p $THREADS -G $ANN -o $E/baselines/stringtie3/stringtie3.gtf $BAM 2> $E/baselines/stringtie3/time.log
  log "stringtie3 done"
fi
if [ ! -s $E/baselines/isoquant/OUT/OUT.transcript_models.gtf ]; then
  mkdir -p $E/baselines/isoquant; log "isoquant start"
  /usr/bin/time -v isoquant --reference $GENOME --genedb $ANN --complete_genedb --bam $BAM --data_type nanopore --threads $THREADS -o $E/baselines/isoquant 2> $E/baselines/isoquant/time.log
  log "isoquant done"
fi
log "evaluate"
(cd $ROOT/python && uv run python gate1b_report.py --exp $E --truth $GT/truth_expressed.gtf --counts $GT/hs_GENCODE38.basic_annotation.counts.tsv.gz > $E/eval/report.log 2>&1) || log "evaluation failed"
log "all done"
