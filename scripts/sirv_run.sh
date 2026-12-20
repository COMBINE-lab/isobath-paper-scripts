#!/bin/bash
# SIRV spike-in evaluation. The 69 SIRV isoforms are known by construction, so this is a real-data
# check whose truth does not come from a simulator. Three annotation regimes mirror the design of
# the Lexogen reference set: the complete annotation, an insufficient one (a random 40% of the
# isoforms withheld, which the methods must discover), and an over-annotated one (decoy structures
# added, which they must not report).
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
S=data/sirv; SIRV=$S/SIRV_Set4_Norm_Sequences_20210507
TRUTH=$SIRV/SIRV_isoforms_multi-fasta-annotation_C_20210507.gtf
FA=$SIRV/SIRV_isoforms_multi-fasta_20210507.fasta
TX=$CARGO_TARGET_DIR/release/isobath
THREADS=${THREADS:-32}
mkdir -p $S/ann

# Annotation regimes, built once and shared by every method.
if [ ! -s $S/ann/insufficient.gtf ]; then
  (cd python && uv run python - <<'PY'
import random, collections
random.seed(1)
src="../data/sirv/SIRV_Set4_Norm_Sequences_20210507/SIRV_isoforms_multi-fasta-annotation_C_20210507.gtf"
lines=[l for l in open(src) if not l.startswith("#")]
tx=sorted({l.split('transcript_id "')[1].split('"')[0] for l in lines})
held=set(random.sample(tx, int(round(0.4*len(tx)))))
with open("../data/sirv/ann/complete.gtf","w") as f: f.writelines(lines)
with open("../data/sirv/ann/insufficient.gtf","w") as f:
    f.writelines(l for l in lines if l.split('transcript_id "')[1].split('"')[0] not in held)
open("../data/sirv/ann/withheld_ids.txt","w").write("\n".join(sorted(held))+"\n")
print(f"{len(tx)} SIRV isoforms; {len(held)} withheld from the insufficient annotation")
PY
  )
  (cd python && uv run python make_decoy_annotation.py --annotation ../$S/ann/complete.gtf --truth ../$TRUTH \
      --out ../$S/ann/overannotated.gtf --ids-out ../$S/ann/decoy_ids.tsv)
fi

for DS in ${DATASETS:-pacbio ont}; do
  BAM=$S/aln/$DS.sirv.bam
  [ -s $BAM ] || { echo "no alignments for $DS yet"; continue; }
  for REGIME in complete insufficient overannotated; do
    ANN=$ROOT/$S/ann/$REGIME.gtf
    D=$S/run/$DS/$REGIME; mkdir -p $D/oracle $D/baselines
    echo "=== $DS $REGIME $(date -Is)"
    if [ ! -s $D/oracle/solve.identify.tsv ]; then
      RUST_LOG=info $TX build-loci --bam $BAM --gtf $ANN --genome $ROOT/$FA --out $D/oracle/loci.jsonl --stats $D/oracle/loci.stats.tsv 2>&1 | grep -oE "built [0-9]+ loci.*" || true
      $TX check-truth --loci $D/oracle/loci.jsonl --truth-gtf $ROOT/$TRUTH --out $D/oracle/truthcheck.tsv
      RUST_LOG=info $TX solve-loci --loci $D/oracle/loci.jsonl --out $D/oracle/solve --lambda 128,256,512 \
        --guided-factors 0 --noise-model span-k --solver auto 2>&1 | grep -oE "identification layer.*" | cut -c1-200 || true
    fi
    if [ ! -s $D/baselines/stringtie3.gtf ]; then
      stringtie -L -p $THREADS -G $ANN -o $D/baselines/stringtie3.gtf $BAM 2> $D/baselines/stringtie3.log
    fi
    if [ ! -s $D/baselines/isoquant/OUT/OUT.transcript_models.gtf ]; then
      isoquant --reference $ROOT/$FA --genedb $ANN --complete_genedb --bam $BAM \
        --data_type $([ $DS = ont ] && echo nanopore || echo pacbio_ccs) --threads $THREADS -o $D/baselines/isoquant > $D/baselines/isoquant.log 2>&1 || echo "isoquant failed"
    fi
    if [ ! -s $D/baselines/bambu/bambu.expressed.gtf ]; then
      mkdir -p $D/baselines/bambu
      $ROOT/env/mm/bambu/bin/Rscript - <<R > $D/baselines/bambu.log 2>&1 || echo "bambu failed"
suppressMessages(library(bambu))
ann <- prepareAnnotations("$ANN")
se <- bambu(reads = "$ROOT/$BAM", annotations = ann, genome = "$ROOT/$FA", ncore = 8, discovery = TRUE, quant = TRUE, verbose = FALSE)
writeBambuOutput(se, path = "$ROOT/$D/baselines/bambu")
R
      [ -s $D/baselines/bambu/counts_transcript.txt ] && (cd python && uv run python bambu_filter.py ../$D/baselines/bambu) || true
    fi
  done
done
echo "all done $(date -Is)"
