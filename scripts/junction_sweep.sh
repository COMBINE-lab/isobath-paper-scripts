#!/bin/bash
# Cost of a stricter relative junction-support threshold, measured where novel isoforms are real.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
GT=data/lrgasp/human_simulation/ground_truth; TX=$CARGO_TARGET_DIR/release/isobath
while pgrep -x isobath > /dev/null; do sleep 60; done
for FRAC in 0.01 0.02; do
  E=experiments/gate_minus1B/ont; P=$E/junc_$FRAC
  rm -rf $P && mkdir -p $P/oracle $P/eval
  ln -s ../truth_support.tsv $P/truth_support.tsv; ln -s ../baselines $P/baselines
  echo "=== ont min-junction-frac $FRAC $(date -Is)"
  RUST_LOG=info $TX build-loci --bam data/lrgasp/human_simulation/aln/human.ONT.sim.splice_ub.bam \
    --gtf data/refs/gencode.v38.basic.annotation.gtf.gz --genome data/refs/GRCh38.primary_assembly.genome.fa \
    --min-junction-frac $FRAC --out $P/oracle/loci.jsonl --stats $P/oracle/loci.stats.tsv 2>&1 | grep -oE "built [0-9]+ loci.*"
  $TX check-truth --loci $P/oracle/loci.jsonl --truth-gtf $GT/truth_expressed.gtf --out $P/oracle/truthcheck.tsv
  awk -F'\t' 'NR>1 && $4>1 {n++; if($8=="true")g++; if($1 ~ /ENSMUST/){nn++; if($8=="true")ng++}} END{printf "truth in graph %.3f; novel in graph %.3f\n", g/n, ng/nn}' $P/oracle/truthcheck.tsv
  RUST_LOG=info $TX solve-loci --loci $P/oracle/loci.jsonl --out $P/oracle/solve --lambda 256 --guided-factors 0 \
    --noise-model span-k --solver auto --over-cap-lambda-scale 8 --identify-min-share 0.78 2>&1 | grep -oE "identification layer.*" | cut -c1-160
  (cd python && uv run python gate1b_report.py --exp ../$P --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz > ../$P/eval/report.log 2>&1) || echo "eval failed"
done
echo "junction sweep done $(date -Is)"
