#!/bin/bash
# Common BAM for LRGASP human ONT simulation (Mode A). Waits for the PacBio alignment to finish.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
cd /scratch1/txp-discovery-recomb2027/data/lrgasp/human_simulation/aln
while [ ! -s flagstat_ub.txt ]; do sleep 60; done
G=/scratch1/mci-recomb2027/refs/gencode_v50/GRCh38.primary_assembly.genome.fa.gz
R=../human.ONT.simulated.fq.gz
OUT=human.ONT.sim.splice_ub.bam
M=/scratch1/txp-discovery-recomb2027/experiments/manifests/lrgasp_human_ont_common_bam.txt
{ echo "date: $(date -Is)"; echo "minimap2: $(minimap2 --version)"; echo "samtools: $(samtools --version | head -1)";
  echo "genome: $G"; echo "reads: $R";
  echo "cmd: minimap2 -t 96 -ax splice -ub -k14 --secondary=no --MD -Y \$G \$R | samtools sort -@16 -m 2G -o $OUT"; } > $M
minimap2 -t 96 -ax splice -ub -k14 --secondary=no --MD -Y $G $R 2> minimap2.ont_ub.log | samtools sort -@16 -m 2G -o $OUT - 2> sort_ont.log
samtools index $OUT
echo "bam sha256 $(sha256sum $OUT | cut -d' ' -f1)" >> $M
samtools flagstat $OUT > flagstat_ont.txt
head -8 flagstat_ont.txt
