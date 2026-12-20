#!/bin/bash
# Gate -1B-lite on LRGASP human PacBio: baselines, truth support, loci, oracle, evaluation.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027
BAM=$ROOT/data/lrgasp/human_simulation/aln/human.PacBio.sim.splice_hq_ub.bam
GT=$ROOT/data/lrgasp/human_simulation/ground_truth
GTF=$ROOT/data/refs/gencode.v38.basic.annotation.gtf.gz
GENOME=$ROOT/data/refs/GRCh38.primary_assembly.genome.fa
E=$ROOT/experiments/gate_minus1B/pacbio
mkdir -p $E/oracle $E/eval
TX=$CARGO_TARGET_DIR/release/isobath
log() { echo "[$(date -Is)] $*" | tee -a $E/runlog.txt; }

# 1. truth support (per truth transcript read support from the common BAM)
if [ ! -s $E/truth_support.tsv ]; then
  log "truth_support start"
  (cd $ROOT/python && uv run python truth_support.py --bam $BAM --truth-gtf $GT/truth_expressed.gtf \
     --read-to-isoform $GT/PacBio.simulated.read_to_isoform.tsv.gz --out $E/truth_support.tsv)
  log "truth_support done"
fi
# 2. loci
if [ ! -s $E/oracle/loci.jsonl ]; then
  log "build-loci start"
  RUST_LOG=info $TX build-loci --bam $BAM --gtf $GTF --genome $GENOME --out $E/oracle/loci.jsonl --stats $E/oracle/loci.stats.tsv 2>&1 | tee -a $E/runlog.txt
  RUST_LOG=info $TX check-truth --loci $E/oracle/loci.jsonl --truth-gtf $GT/truth_expressed.gtf --out $E/oracle/truthcheck.tsv
  log "build-loci done"
fi
# 3. oracle
if [ ! -s $E/oracle/solve.paths.tsv ]; then
  log "solve-loci start"
  RUST_LOG=info $TX solve-loci --loci $E/oracle/loci.jsonl --out $E/oracle/solve --lambda 0.5,1,2,4,8 --path-cap 20000 --noise-model empirical --noise-eps 0.02 --lambda-junction 1.0 2>&1 | tee -a $E/runlog.txt
  log "solve-loci done"
fi
# 4. baselines (in parallel with nothing else here)
bash $ROOT/scripts/run_baselines_pacbio.sh
log "all done"
