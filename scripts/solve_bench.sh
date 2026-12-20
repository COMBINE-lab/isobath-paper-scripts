#!/bin/bash
# Timed solver runs. Output goes under /scratch1 (cache/bench): a solve of the human transcriptome
# writes about half a gigabyte, and repeated timing runs on the small shared /tmp volume fill it.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
B=$ROOT/cache/bench; mkdir -p $B
LOCI=${LOCI:-$ROOT/experiments/benchmark/pacbio/loci.jsonl}
REF=${REF:-$ROOT/experiments/benchmark/pacbio}
for rep in $(seq ${REPS:-2}); do
  /usr/bin/time -v -o $B/t$rep.txt env RAYON_NUM_THREADS=${THREADS:-16} $CARGO_TARGET_DIR/release/isobath solve-loci \
    --loci $LOCI --out $B/s --lambda 256 --guided-factors 0 --noise-model span-k --solver auto \
    --over-cap-lambda-scale 1 --novel-min-theta 0.01 >/dev/null 2>&1
  echo "rep$rep wall=$(awk -F': ' '/Elapsed \(wall/{print $NF}' $B/t$rep.txt) user=$(awk -F': ' '/User time/{print $NF}' $B/t$rep.txt) rss_kb=$(awk -F': ' '/Maximum resident/{print $NF}' $B/t$rep.txt)"
done
for f in identify families ends; do
  if [ -s "$REF/solve.$f.tsv" ]; then
    cmp -s $B/s.$f.tsv $REF/solve.$f.tsv && echo "$f: identical" || echo "$f: $(diff $B/s.$f.tsv $REF/solve.$f.tsv | wc -l) diff lines of $(wc -l < $B/s.$f.tsv)"
  fi
done
echo "colgen (excluding the timing column): $(diff <(cut -f1-11 $B/s.colgen.tsv) <(cut -f1-11 $REF/solve.colgen.tsv) | wc -l) diff lines"
echo BENCH_DONE
