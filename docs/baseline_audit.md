# Baseline audit

All Mode A runs use the common BAM `data/lrgasp/human_simulation/aln/human.PacBio.sim.splice_hq_ub.bam`
(manifest `experiments/manifests/lrgasp_human_pacbio_common_bam.txt`) and the GENCODE v38 basic
annotation (novel truth isoforms are absent from it by construction). Scripts under `scripts/`.

| Tool | Version | Install | Mode A command (see script) | Notes / thresholds |
|---|---|---|---|---|
| StringTie3 | 3.0.3 (release binary) | `env/bin/stringtie` | `stringtie -L -p 32 -G ann.gtf -o out.gtf bam` (`run_baselines_pacbio.sh`) | long-read mode; default `-f` 0.01 isoform fraction, `-c` coverage, poly(A) artifact handling |
| IsoQuant | 4.0.0 (bioconda) | `env/mm/lr/bin/isoquant` | `isoquant --reference fa --genedb ann.gtf --complete_genedb --bam bam --data_type pacbio_ccs --threads 32` | default model-construction strategy for pacbio_ccs; internal splice correction |
| LRAA | v0.17.7, commit 3242395 (2026-06-28), source | `env/LongReadAlignmentAssembler` + `env/lraa-venv` (podman image unusable: rootless UID mapping) | `LRAA --genome fa --bam bam --gtf ann.gtf --HiFi --num_parallel_contigs 8 --num_threads_per_worker 4 -o lraa` (`run_lraa_pacbio.sh`) | 1% gene-fraction filter, 1000-RCC cap, TSS/polyA ≥5 reads & ≥5%, internal-priming filter |
| Bambu | 3.12.1 (bioconda `bioconductor-bambu`, R 4.5.3) | `env/mm/bambu` (source install under the R module failed: Rhtslib needs curl headers) | `bambu(reads=bam, annotations=prepareAnnotations(ann), genome=fa, discovery=TRUE)` (`run_bambu_pacbio.sh`) | default NDR (recommended, auto-calibrated) |
| FLAIR | 3.0.1 (bioconda) | `env/mm/lr/bin/flair` | to define: `flair correct` (bed12 from BAM) → `flair collapse -g fa -q corrected.bed -r reads --gtf ann.gtf` | needs reads FASTQ; Mode A uses BAM-derived bed12 |

Runtime and peak RSS are recorded by `/usr/bin/time -v` in each tool's `time.log`. PacBio (10M reads,
32 threads unless noted): StringTie3 5 min; IsoQuant 31 min; Bambu 15 min / 15.6 GB (16 cores);
LRAA 4 h 48 min / 25 GB (8 contigs × 4 threads; 47,181 transcripts); FLAIR 13 min / 2.2 GB (44,252
transcripts). ONT (30M reads): StringTie3 6 min; IsoQuant 1 h 09 min / 10.5 GB; Bambu 54 min / 29.6 GB; LRAA 4 h 33 min
(64,041 transcripts; its final `gtf_to_bed_format.pl` step failed after the GTF and quant files were
written, exit status 1; the GTF is used); FLAIR 26 min (157,394 transcripts).
