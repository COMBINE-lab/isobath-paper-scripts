#!/bin/bash
# Truth-sparsification control: all reads of a random 50% of expressed annotated isoforms removed;
# how often does each method still report them? (empirical false-commit rate under a real null)
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
GT=data/lrgasp/human_simulation/ground_truth; GENOME=data/refs/GRCh38.primary_assembly.genome.fa
ANN=$ROOT/experiments/gate_minus1B/pacbio/baselines/annotation.gtf; GTF=data/refs/gencode.v38.basic.annotation.gtf.gz
TX=$CARGO_TARGET_DIR/release/isobath; THREADS=${THREADS:-32}
for DS in ${DATASETS:-ont pacbio}; do
  D=experiments/controls/sparsify/$DS; mkdir -p $D/oracle $D/baselines/stringtie3 $D/baselines/bambu $D/eval
  if [ $DS = ont ]; then R2I=$GT/ONT.simulated.read_to_isoform.tsv.gz; else R2I=$GT/PacBio.simulated.read_to_isoform.tsv.gz; fi
  until [ -s $D/reads.bam.bai ]; do sleep 60; done
  echo "=== sparsify $DS $(date -Is)"
  if [ ! -s $D/truth_support.tsv ]; then
    (cd python && uv run python truth_support.py --bam ../$D/reads.bam --truth-gtf ../$GT/truth_expressed.gtf --read-to-isoform ../$R2I --out ../$D/truth_support.tsv)
  fi
  if [ ! -s $D/oracle/solve.identify.tsv ]; then
    RUST_LOG=info $TX build-loci --bam $D/reads.bam --gtf $GTF --genome $GENOME --out $D/oracle/loci.jsonl --stats $D/oracle/loci.stats.tsv 2>&1 | grep -oE "built [0-9]+ loci.*"
    $TX check-truth --loci $D/oracle/loci.jsonl --truth-gtf $GT/truth_expressed.gtf --out $D/oracle/truthcheck.tsv
    RUST_LOG=info $TX solve-loci --loci $D/oracle/loci.jsonl --out $D/oracle/solve --lambda 2,8 --guided-factors 0 --noise-model uniform --lambda-junction 1.0 --identify-noise span-k 2>&1 | grep -oE "end model.*|background weight.*|identification layer.*" | cut -c1-300
  fi
  if [ ! -s $D/baselines/stringtie3/stringtie3.gtf ]; then
    stringtie -L -p $THREADS -G $ANN -o $D/baselines/stringtie3/stringtie3.gtf $D/reads.bam 2> $D/baselines/stringtie3/log.txt
  fi
  if [ ! -s $D/baselines/bambu/bambu.expressed.gtf ]; then
    $ROOT/env/mm/bambu/bin/Rscript - <<R > $D/baselines/bambu/log.txt 2>&1
suppressMessages(library(bambu))
ann <- prepareAnnotations("$ANN")
se <- bambu(reads = "$ROOT/$D/reads.bam", annotations = ann, genome = "$ROOT/$GENOME", ncore = 16, discovery = TRUE, quant = TRUE, verbose = FALSE)
writeBambuOutput(se, path = "$ROOT/$D/baselines/bambu")
R
    (cd python && uv run python bambu_filter.py ../$D/baselines/bambu)
  fi
  (cd python && uv run python gate1b_report.py --exp ../$D --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz --baselines stringtie3=baselines/stringtie3/stringtie3.gtf bambu=baselines/bambu/bambu.expressed.gtf > ../$D/eval/report.log 2>&1) || echo "$DS: evaluation failed"
  PREDS="stringtie3=../$D/baselines/stringtie3/stringtie3.gtf bambu=../$D/baselines/bambu/bambu.expressed.gtf"
  for g in $D/oracle/solve.lambda8.*.gtf; do PREDS="$PREDS oracle-$(basename $g .gtf | sed s/solve.//)=../$g"; done
  (cd python && uv run python control_report.py --targets-gtf ../$GT/truth_expressed.gtf --target-ids ../$D/targets.txt --pred $PREDS --regions ../$D/eval/panel_heldout.tsv --out ../$D/eval/depleted_rates.tsv 2>&1 | grep -v Warning)
done
echo "all done $(date -Is)"
