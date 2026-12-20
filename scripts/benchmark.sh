#!/bin/bash
# Runtime and peak memory of every method on the same input.
#
# All methods read the same coordinate-sorted BAM and the same annotation, and all are given the same
# number of threads, so the numbers are comparable. Alignment is excluded because it is shared: every
# method here consumes an existing BAM. Our figure is the sum of both stages, graph construction and
# solving, since a user must run both. Peak resident memory is the maximum over the stages, not the
# sum, because they run one after the other.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
W=data/wtc11; ANN=$ROOT/$W/annotation.gtf; FA=$ROOT/data/refs/GRCh38.primary_assembly.genome.fa
TX=$CARGO_TARGET_DIR/release/isobath
T=${THREADS:-16}
B=experiments/benchmark; mkdir -p $B
OUT=$B/timings.tsv
[ -s $OUT ] || echo -e "dataset\tmethod\tstage\tthreads\twall_s\tuser_s\tmax_rss_kb" > $OUT

run() {  # dataset method stage cmd...
  local ds=$1 m=$2 st=$3; shift 3
  local tf=$B/$ds.$m.$st.time
  echo "[$(date -Is)] $ds $m $st"
  /usr/bin/time -v -o $tf "$@" > $B/$ds.$m.$st.log 2>&1 || { echo "  FAILED"; return 0; }
  local wall=$(awk -F': ' '/Elapsed \(wall clock\)/{print $NF}' $tf | awk -F: '{if(NF==3) print $1*3600+$2*60+$3; else print $1*60+$2}')
  local user=$(awk -F': ' '/User time/{print $NF}' $tf)
  local rss=$(awk -F': ' '/Maximum resident/{print $NF}' $tf)
  echo -e "$ds\t$m\t$st\t$T\t$wall\t$user\t$rss" >> $OUT
  echo "  wall ${wall}s  rss ${rss}kb"
}

for DS in ${DATASETS:-pacbio ont}; do
  BAM=$ROOT/$W/aln/$DS.bam
  SCALE=$([ $DS = ont ] && echo 8 || echo 1)
  D=$B/$DS; mkdir -p $D

  RAYON_NUM_THREADS=$T run $DS ours build $TX build-loci --bam $BAM --gtf $ANN --genome $FA \
    --min-terminal-overlap 5 --clip-site-tol 10 --out $D/loci.jsonl --stats $D/loci.stats.tsv
  RAYON_NUM_THREADS=$T run $DS ours solve $TX solve-loci --loci $D/loci.jsonl --out $D/solve \
    --lambda 256 --guided-factors 0 --noise-model span-k --solver auto \
    --over-cap-lambda-scale $SCALE --novel-min-theta 0.01

  run $DS stringtie3 all stringtie -L -p $T -G $ANN -o $D/stringtie3.gtf $BAM

  run $DS isoquant all isoquant --reference $FA --genedb $ANN --complete_genedb --bam $BAM \
    --data_type $([ $DS = ont ] && echo nanopore || echo pacbio_ccs) --threads $T -o $D/isoquant

  cat > $D/bambu.R <<R
suppressMessages(library(bambu))
ann <- prepareAnnotations("$ANN")
se <- bambu(reads = "$BAM", annotations = ann, genome = "$FA", ncore = $T, discovery = TRUE, quant = TRUE, verbose = FALSE)
writeBambuOutput(se, path = "$ROOT/$D/bambu")
R
  mkdir -p $D/bambu
  run $DS bambu all $ROOT/env/mm/bambu/bin/Rscript $D/bambu.R
done
echo "benchmark done $(date -Is)"
column -t $OUT
