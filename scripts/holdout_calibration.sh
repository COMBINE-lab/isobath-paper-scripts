#!/bin/bash
# Calibration run for novel-discovery FDR control. A random fraction of the annotation is withheld
# from the model. Transcripts recovered from that withheld set are real transcripts that the model
# had to discover, so they give the score distribution of genuine novel discoveries — the component
# that cannot be estimated by treating "does not match the annotation" as false.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
GT=data/lrgasp/human_simulation/ground_truth; TX=$CARGO_TARGET_DIR/release/isobath
FRACTION=${FRACTION:-0.2}
while pgrep -x isobath > /dev/null; do sleep 60; done
for DS in ${DATASETS:-ont}; do
  E=experiments/gate_minus1B/$DS; P=$E/holdout
  BAM=data/lrgasp/human_simulation/aln/human.ONT.sim.splice_ub.bam
  [ $DS = pacbio ] && BAM=data/lrgasp/human_simulation/aln/human.PacBio.sim.splice_hq_ub.bam
  rm -rf $P && mkdir -p $P/oracle $P/eval
  ln -s ../truth_support.tsv $P/truth_support.tsv; ln -s ../baselines $P/baselines
  (cd python && uv run python - <<PY
import gzip, random, collections
random.seed(7)
src="../data/refs/gencode.v38.basic.annotation.gtf.gz"
keep=[]; held=set(); tx=set()
lines=[]
with gzip.open(src,"rt") as f:
    for line in f:
        if line.startswith("#"): continue
        a=line.split("\t")
        if len(a)<9 or a[2] not in ("exon","transcript","gene"): continue
        lines.append(line)
        if 'transcript_id "' in a[8]: tx.add(a[8].split('transcript_id "')[1].split('"')[0])
held=set(random.sample(sorted(tx), int(round($FRACTION*len(tx)))))
with open("../$P/annotation.gtf","w") as o:
    for line in lines:
        a=line.split("\t")
        t=a[8].split('transcript_id "')[1].split('"')[0] if 'transcript_id "' in a[8] else None
        if t is None or t not in held: o.write(line)
open("../$P/withheld_ids.txt","w").write("\n".join(sorted(held))+"\n")
print(f"{len(tx)} annotated transcripts, {len(held)} withheld")
PY
  )
  echo "=== $DS holdout $(date -Is)"
  RUST_LOG=info $TX build-loci --bam $BAM --gtf $P/annotation.gtf --genome data/refs/GRCh38.primary_assembly.genome.fa \
    --out $P/oracle/loci.jsonl --stats $P/oracle/loci.stats.tsv 2>&1 | grep -oE "built [0-9]+ loci.*"
  $TX check-truth --loci $P/oracle/loci.jsonl --truth-gtf $GT/truth_expressed.gtf --out $P/oracle/truthcheck.tsv
  RUST_LOG=info $TX solve-loci --loci $P/oracle/loci.jsonl --out $P/oracle/solve --lambda 256 --guided-factors 0 \
    --noise-model span-k --solver auto --over-cap-lambda-scale 8 --identify-min-share 0.78 2>&1 | grep -oE "identification layer.*" | cut -c1-160
  (cd python && uv run python gate1b_report.py --exp ../$P --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz --annotation ../$P/annotation.gtf > ../$P/eval/report.log 2>&1) || echo "eval failed"
done
echo "holdout done $(date -Is)"
