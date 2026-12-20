#!/bin/bash
# Gate -1C partial-read stress on LRGASP human PacBio: truncate/drop reads of a 50% target subset of
# truth transcripts, rerun the oracle and StringTie3/IsoQuant on the modified BAMs, evaluate targets.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027
BAM=$ROOT/data/lrgasp/human_simulation/aln/human.PacBio.sim.splice_hq_ub.bam
GT=$ROOT/data/lrgasp/human_simulation/ground_truth
GTF=$ROOT/data/refs/gencode.v38.basic.annotation.gtf.gz
GENOME=$ROOT/data/refs/GRCh38.primary_assembly.genome.fa
E=$ROOT/experiments/gate_minus1C/pacbio
TX=$CARGO_TARGET_DIR/release/isobath
THREADS=${THREADS:-32}
mkdir -p $E
log() { echo "[$(date -Is)] $*" | tee -a $E/runlog.txt; }

for cond in "nofl --mode nofl" "trunc_deg --mode trunc --p5 0.85 --p3 0.3" "trunc_heavy --mode trunc --p5 0.85 --p3 0.5"; do
  set -- $cond; name=$1; shift
  D=$E/$name; mkdir -p $D/oracle $D/baselines
  if [ ! -s $D/reads.bam ]; then
    log "$name: truncate_bam"
    (cd $ROOT/python && uv run python truncate_bam.py --bam $BAM --out $D/reads.bam --truth-gtf $GT/truth_expressed.gtf \
        --read-to-isoform $GT/PacBio.simulated.read_to_isoform.tsv.gz --target-frac 0.5 --seed 1 --targets-out $D/targets.txt "$@" | tee -a $E/runlog.txt)
  fi
  if [ ! -s $D/truth_support.tsv ]; then
    (cd $ROOT/python && uv run python truth_support.py --bam $D/reads.bam --truth-gtf $GT/truth_expressed.gtf \
        --read-to-isoform $GT/PacBio.simulated.read_to_isoform.tsv.gz --out $D/truth_support.tsv)
  fi
  if [ ! -s $D/oracle/solve.paths.tsv ]; then
    log "$name: oracle"
    $TX build-loci --bam $D/reads.bam --gtf $GTF --genome $GENOME --out $D/oracle/loci.jsonl --stats $D/oracle/loci.stats.tsv
    $TX check-truth --loci $D/oracle/loci.jsonl --truth-gtf $GT/truth_expressed.gtf --out $D/oracle/truthcheck.tsv
    $TX solve-loci --loci $D/oracle/loci.jsonl --out $D/oracle/solve --lambda 0.5,1,2,4,8 --noise-model empirical --noise-eps 0.02 --lambda-junction 1.0
  fi
  if [ ! -s $D/baselines/stringtie3/stringtie3.gtf ]; then
    log "$name: stringtie3"
    mkdir -p $D/baselines/stringtie3
    stringtie -L -p $THREADS -G $ROOT/experiments/gate_minus1B/pacbio/baselines/annotation.gtf -o $D/baselines/stringtie3/stringtie3.gtf $D/reads.bam 2> $D/baselines/stringtie3/log.txt
  fi
  if [ ! -s $D/baselines/isoquant/OUT/OUT.transcript_models.gtf ]; then
    log "$name: isoquant"
    mkdir -p $D/baselines/isoquant
    isoquant --reference $GENOME --genedb $ROOT/experiments/gate_minus1B/pacbio/baselines/annotation.gtf --complete_genedb --bam $D/reads.bam \
        --data_type pacbio_ccs --threads $THREADS -o $D/baselines/isoquant > $D/baselines/isoquant/log.txt 2>&1
  fi
  log "$name: evaluate"
  (cd $ROOT/python && uv run python gate1b_report.py --exp $D --truth $GT/truth_expressed.gtf --counts $GT/hs_GENCODE38.basic_annotation.counts.tsv.gz > $D/report.log 2>&1) || log "$name: evaluation failed"
done
log "all done"
