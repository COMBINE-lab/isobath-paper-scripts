#!/bin/bash
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
S=data/sirv; FA=$S/SIRV_Set4_Norm_Sequences_20210507/SIRV_isoforms_multi-fasta_20210507.fasta
for DS in pacbio ont; do for REGIME in complete insufficient overannotated; do
  D=$S/run/$DS/$REGIME; rm -rf $D/baselines/isoquant
  echo "=== isoquant $DS $REGIME $(date -Is)"
  isoquant --reference $ROOT/$FA --genedb $ROOT/$S/ann/$REGIME.records.gtf --complete_genedb --bam $ROOT/$S/aln/$DS.sirv.bam \
    --data_type $([ $DS = ont ] && echo nanopore || echo pacbio_ccs) --threads 16 -o $D/baselines/isoquant > $D/baselines/isoquant.log 2>&1 \
    && echo "  ok: $(awk -F'\t' '$3=="transcript"' $D/baselines/isoquant/OUT/OUT.transcript_models.gtf 2>/dev/null | wc -l) models" \
    || { echo "  failed:"; tail -2 $D/baselines/isoquant.log | cut -c1-140; }
done; done
echo "isoquant sirv done $(date -Is)"
