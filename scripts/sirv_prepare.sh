#!/bin/bash
# Real-data check on SIRV spike-ins: align the LRGASP WTC11 reads to GRCh38 plus the seven SIRV
# sequences, so that human reads compete for the spike-in alignments as they do in a real analysis,
# then keep the SIRV contigs.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
S=data/sirv; REF=$S/ref; mkdir -p $REF $S/aln
SIRV=$S/SIRV_Set4_Norm_Sequences_20210507
THREADS=${THREADS:-64}

if [ ! -s $REF/grch38_sirv.fa ]; then
  echo "[$(date -Is)] combined reference"
  cat data/refs/GRCh38.primary_assembly.genome.fa $SIRV/SIRV_isoforms_multi-fasta_20210507.fasta > $REF/grch38_sirv.fa
  samtools faidx $REF/grch38_sirv.fa
fi

align() {  # name, preset, extra, fastq...
  local name=$1 preset=$2 extra=$3; shift 3
  [ -s $S/aln/$name.sirv.bam ] && { echo "[$(date -Is)] $name already aligned"; return; }
  echo "[$(date -Is)] aligning $name"
  minimap2 -t $THREADS -ax $preset $extra --secondary=no --MD -Y $REF/grch38_sirv.fa "$@" 2> $S/aln/$name.mm2.log \
    | samtools view -@ 8 -b - \
    | samtools sort -@ 8 -m 2G -o $S/aln/$name.all.bam -
  samtools index -@ 8 $S/aln/$name.all.bam
  samtools view -@ 8 -b $S/aln/$name.all.bam SIRV1 SIRV2 SIRV3 SIRV4 SIRV5 SIRV6 SIRV7 > $S/aln/$name.sirv.bam
  samtools index $S/aln/$name.sirv.bam
  echo "[$(date -Is)] $name: $(samtools view -c $S/aln/$name.sirv.bam) SIRV alignments of $(samtools view -c -F 0x900 $S/aln/$name.all.bam) primary"
}

align ont "splice" "-ub -k14" $S/wtc11_ont_cdna.fastq.gz
align pacbio "splice:hq" "-ub" $S/wtc11_pacbio_ENCFF563QZR.fastq.gz $S/wtc11_pacbio_ENCFF370NFS.fastq.gz $S/wtc11_pacbio_ENCFF245IPA.fastq.gz
echo "[$(date -Is)] done"
