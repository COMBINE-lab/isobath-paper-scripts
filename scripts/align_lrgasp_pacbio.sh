#!/bin/bash
# Common BAM for LRGASP human PacBio simulation (Mode A). -ub chosen after per-read truth check.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
cd /scratch1/txp-discovery-recomb2027/data/lrgasp/human_simulation/aln
G=/scratch1/mci-recomb2027/refs/gencode_v50/GRCh38.primary_assembly.genome.fa.gz
R=../human.PacBio.simulated.fasta.gz
OUT=human.PacBio.sim.splice_hq_ub.bam
M=/scratch1/txp-discovery-recomb2027/experiments/manifests/lrgasp_human_pacbio_common_bam.txt
{ echo "date: $(date -Is)"; echo "minimap2: $(minimap2 --version)"; echo "samtools: $(samtools --version | head -1)";
  echo "genome: $G"; echo "reads: $R";
  echo "note: -ub chosen over -uf after per-read truth check on 3729 reads: junction-exact 0.998 vs 0.758 (reads are unoriented)";
  echo "cmd: minimap2 -t 96 -ax splice:hq -ub --secondary=no --MD -Y \$G \$R | samtools sort -@16 -m 2G -o $OUT"; } > $M
minimap2 -t 96 -ax splice:hq -ub --secondary=no --MD -Y $G $R 2> minimap2.pacbio_ub.log | samtools sort -@16 -m 2G -o $OUT - 2> sort_ub.log
samtools index $OUT
echo "bam sha256 $(sha256sum $OUT | cut -d' ' -f1)" >> $M
samtools flagstat $OUT > flagstat_ub.txt
head -8 flagstat_ub.txt
