#!/bin/bash
# Real human data: the LRGASP WTC11 libraries, whole transcriptome. These are the same reads the SIRV
# spike-in evaluation is drawn from, aligned to GRCh38 plus the seven SIRV sequences. Here we drop the
# spike-in contigs and keep the human transcriptome, which gives a genome-wide evaluation on real
# reads whose truncation behaviour is not produced by a simulator.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
W=data/wtc11; mkdir -p $W/aln
THREADS=${THREADS:-32}

# Human-only alignments, so that spike-in reads do not enter the transcriptome evaluation.
HUMAN=$(samtools view -H data/sirv/aln/ont.all.bam | awk '$1=="@SQ"{split($2,a,":"); if (a[2] !~ /^SIRV/) printf "%s ", a[2]}')
for DS in ont pacbio; do
  [ -s $W/aln/$DS.bam ] && continue
  echo "[$(date -Is)] extracting human alignments for $DS"
  samtools view -@ $THREADS -b data/sirv/aln/$DS.all.bam $HUMAN > $W/aln/$DS.bam
  samtools index -@ $THREADS $W/aln/$DS.bam
  echo "[$(date -Is)] $DS: $(samtools view -c -F 0x900 $W/aln/$DS.bam) primary alignments"
done

# The annotation given to every method: GENCODE v38 basic, unmodified.
if [ ! -s $W/annotation.gtf ]; then
  zcat data/refs/gencode.v38.basic.annotation.gtf.gz > $W/annotation.gtf
fi
echo "prepare done $(date -Is)"
