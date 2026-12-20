#!/bin/bash
# Junction-error model: rebuild the ONT loci with read-through corrections for unannotated
# junctions, then solve and evaluate with the final configuration.
cd /scratch1/txp-discovery-recomb2027
source env/env.sh
while pgrep -x isobath > /dev/null; do sleep 60; done
TX=$CARGO_TARGET_DIR/staging/release/isobath
GT=data/lrgasp/human_simulation/ground_truth
E=experiments/gate_minus1B/ont; P=$E/builder_J1
rm -rf $P && mkdir -p $P/oracle $P/eval
ln -s ../truth_support.tsv $P/truth_support.tsv; ln -s ../baselines $P/baselines
echo "=== ont builder_J1 $(date -Is)"
RUST_LOG=info $TX build-loci --bam data/lrgasp/human_simulation/aln/human.ONT.sim.splice_ub.bam \
  --gtf data/refs/gencode.v38.basic.annotation.gtf.gz --genome data/refs/GRCh38.primary_assembly.genome.fa \
  --junction-error 0.08 --out $P/oracle/loci.jsonl --stats $P/oracle/loci.stats.tsv 2>&1 | grep -oE "built [0-9]+ loci.*"
$TX check-truth --loci $P/oracle/loci.jsonl --truth-gtf $GT/truth_expressed.gtf --out $P/oracle/truthcheck.tsv
RUST_LOG=info $TX solve-loci --loci $P/oracle/loci.jsonl --out $P/oracle/solve \
  --lambda 128,256,512 --guided-factors 0 --noise-model span-k --solver auto --over-cap-lambda-scale 8 2>&1 | grep -oE "identification layer.*" | cut -c1-160
(cd python && uv run python gate1b_report.py --exp ../$P --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz > ../$P/eval/report.log 2>&1) || echo "eval failed"
echo "queue J1 done $(date -Is)"
