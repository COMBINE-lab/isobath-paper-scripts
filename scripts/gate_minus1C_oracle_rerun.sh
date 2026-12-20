#!/bin/bash
# Rerun only the oracle stages of Gate -1C (all conditions) with the current binary, then re-evaluate.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027
GT=$ROOT/data/lrgasp/human_simulation/ground_truth
GTF=$ROOT/data/refs/gencode.v38.basic.annotation.gtf.gz
GENOME=$ROOT/data/refs/GRCh38.primary_assembly.genome.fa
E=$ROOT/experiments/gate_minus1C/pacbio
TX=$CARGO_TARGET_DIR/release/isobath
for name in nofl trunc_deg trunc_heavy; do
  D=$E/$name
  [ -s $D/reads.bam ] || { echo "skip $name (no BAM yet)"; continue; }
  rm -rf $D/oracle_prev && mkdir -p $D/oracle_prev && mv $D/oracle/* $D/oracle_prev/ 2>/dev/null || true
  mkdir -p $D/oracle
  echo "[$(date -Is)] $name: oracle rerun"
  $TX build-loci --bam $D/reads.bam --gtf $GTF --genome $GENOME --out $D/oracle/loci.jsonl --stats $D/oracle/loci.stats.tsv
  $TX check-truth --loci $D/oracle/loci.jsonl --truth-gtf $GT/truth_expressed.gtf --out $D/oracle/truthcheck.tsv
  $TX solve-loci --loci $D/oracle/loci.jsonl --out $D/oracle/solve --lambda 0.5,1,2,4,8 --noise-model empirical --noise-eps 0.02 --lambda-junction 1.0
  (cd $ROOT/python && uv run python gate1b_report.py --exp $D --truth $GT/truth_expressed.gtf --counts $GT/hs_GENCODE38.basic_annotation.counts.tsv.gz > $D/report_rerun.log 2>&1) || echo "$name: evaluation failed"
done
echo "[$(date -Is)] done"
