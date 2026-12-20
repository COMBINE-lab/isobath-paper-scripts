#!/bin/bash
# Decoy over-annotation control: rerun the oracle (+ identification layer), StringTie3 and Bambu
# with an annotation that carries one exon-skip and one combination decoy per expressed gene.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
GT=data/lrgasp/human_simulation/ground_truth; GENOME=data/refs/GRCh38.primary_assembly.genome.fa
ANN=$ROOT/data/refs/annotation.decoy.gtf; TX=$CARGO_TARGET_DIR/release/isobath; THREADS=${THREADS:-32}
for DS in ${DATASETS:-ont pacbio}; do
  if [ $DS = ont ]; then BAM=data/lrgasp/human_simulation/aln/human.ONT.sim.splice_ub.bam; else BAM=data/lrgasp/human_simulation/aln/human.PacBio.sim.splice_hq_ub.bam; fi
  D=experiments/controls/decoy/${SUBDIR:-$DS}; mkdir -p $D/oracle $D/baselines/stringtie3 $D/baselines/bambu $D/eval
  [ -e $D/truth_support.tsv ] || ln -s ../../../gate_minus1B/$DS/truth_support.tsv $D/truth_support.tsv
  echo "=== decoy $DS $(date -Is)"
  if [ ! -s $D/oracle/solve.identify.tsv ]; then
    RUST_LOG=info $TX build-loci --bam $BAM --gtf $ANN --genome $GENOME --out $D/oracle/loci.jsonl --stats $D/oracle/loci.stats.tsv 2>&1 | grep -oE "built [0-9]+ loci.*"
    $TX check-truth --loci $D/oracle/loci.jsonl --truth-gtf $GT/truth_expressed.gtf --out $D/oracle/truthcheck.tsv
    RUST_LOG=info $TX solve-loci --loci $D/oracle/loci.jsonl --out $D/oracle/solve --guided-factors 0 ${SOLVE_ARGS:-} 2>&1 | grep -oE "end model.*|background weight.*|identification layer.*" | cut -c1-300
  fi
  if [ ! -s $D/baselines/stringtie3/stringtie3.gtf ]; then
    stringtie -L -p $THREADS -G $ANN -o $D/baselines/stringtie3/stringtie3.gtf $BAM 2> $D/baselines/stringtie3/log.txt
  fi
  if [ ! -s $D/baselines/bambu/bambu.expressed.gtf ]; then
    $ROOT/env/mm/bambu/bin/Rscript - <<R > $D/baselines/bambu/log.txt 2>&1
suppressMessages(library(bambu))
ann <- prepareAnnotations("$ANN")
se <- bambu(reads = "$ROOT/$BAM", annotations = ann, genome = "$ROOT/$GENOME", ncore = 16, discovery = TRUE, quant = TRUE, verbose = FALSE)
writeBambuOutput(se, path = "$ROOT/$D/baselines/bambu")
R
    (cd python && uv run python bambu_filter.py ../$D/baselines/bambu)
  fi
  (cd python && uv run python gate1b_report.py --exp ../$D --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz --annotation $ANN --baselines stringtie3=baselines/stringtie3/stringtie3.gtf bambu=baselines/bambu/bambu.expressed.gtf > ../$D/eval/report.log 2>&1) || echo "$DS: evaluation failed"
  PREDS="stringtie3=../$D/baselines/stringtie3/stringtie3.gtf bambu=../$D/baselines/bambu/bambu.expressed.gtf"
  for g in $D/oracle/solve.lambda*.g0*.gtf; do PREDS="$PREDS oracle-$(basename $g .gtf | sed s/solve.//)=../$g"; done
  (cd python && uv run python decoy_calibration.py --identify ../$D/oracle/solve.identify.tsv --panel ../$D/eval/panel_all.tsv --kinds ../data/refs/decoy_ids.tsv --out ../$D/eval/decoy_calibration.tsv 2>&1 | grep -v Warning)
  (cd python && uv run python control_report.py --targets-gtf $ANN --target-ids <(cut -f1 ../data/refs/decoy_ids.tsv | tail -n +2) --kinds ../data/refs/decoy_ids.tsv --pred $PREDS --regions ../$D/eval/panel_heldout.tsv --out ../$D/eval/decoy_rates.tsv 2>&1 | grep -v Warning)
done
echo "all done $(date -Is)"
