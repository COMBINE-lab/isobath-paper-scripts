# Reproducing the Isobath paper

Benchmark runners, evaluation utilities, prior-training scripts, and figure generators used to produce
the results in [`isobath-paper`](https://github.com/COMBINE-lab/isobath-paper). The tool itself lives
in [`isobath`](https://github.com/COMBINE-lab/isobath) (`v0.1.1`, also available via Bioconda and
crates.io).

## Software versions

| Tool | Version / source |
|---|---|
| **Isobath** | `0.1.1` (`conda install -c bioconda isobath`, `cargo install isobath-cli`, or built from [`COMBINE-lab/isobath`](https://github.com/COMBINE-lab/isobath)) |
| **IsoQuant** | `4.0.0` (`--complete_genedb` in guided mode, omitted in *de novo* mode; `--data_type pacbio_ccs` or `nanopore`) |
| **Bambu** | `3.12.1` (R / Bioconductor; `discovery=TRUE, quant=TRUE`, filtered to expressed transcripts via `python/bambu_filter.py`; reference-guided only) |
| **StringTie3** | `3.0.3` (`-L -G` in guided mode, `-L` in *de novo* mode) |
| **Oarfish** | `0.14.0` (`--genome-alignments --model-coverage`, `--genome-alignments --model-truncation`, and transcriptome mode `--reads --annotated --infer-genes --model-truncation`) |
| **Aligner & utilities** | `minimap2`, `samtools`, `gffcompare` (`spearfish` is also supported as a spliced aligner) |
| **Python environment** | Python 3.12 (`cd python && uv sync`, or install `numpy`, `pandas`, `scipy`, `pysam`, `matplotlib`, `scikit-learn`) |

Source `env.sh` before running pipelines and override `TXP_ROOT` / `ISOBATH_BIN` for your local
workspace layout.

## Reference-guided, annotation-free, and cohort commands

The exact `isobath 0.1.1` commands documented in Supplementary Section S1.4:

```sh
# Reference-guided single-sample assembly
isobath assemble --bam reads.bam --gtf annotation.gtf --genome genome.fa \
  --preset pacbio|ont|ont-drna --out-dir out --threads 16

# Pure annotation-free (de novo) assembly (omit --gtf)
isobath assemble --bam reads.bam --genome genome.fa \
  --preset pacbio|ont|ont-drna --out-dir out --threads 16

# In-sample self-withholding structural prior (reference-guided)
isobath assemble --bam reads.bam --gtf annotation.gtf --genome genome.fa \
  --preset ont --novel-prior self --out-dir out --threads 16

# Conditional 95% profile-likelihood confidence intervals
isobath assemble --bam reads.bam --gtf annotation.gtf --genome genome.fa \
  --preset ont --intervals true --out-dir out --threads 16

# Multi-sample / cross-platform cohort inference
isobath build-loci --bam sample1.bam --gtf annotation.gtf --genome genome.fa --preset pacbio --out s1.loci.jsonl.gz
isobath build-loci --bam sample2.bam --gtf annotation.gtf --genome genome.fa --preset ont    --out s2.loci.jsonl.gz
isobath solve-cohort --loci s1.loci.jsonl.gz,s2.loci.jsonl.gz --names s1,s2 --out cohort_out --threads 16
```

## Datasets and accessions

| Dataset | Source / accessions | Role in paper |
|---|---|---|
| LRGASP human simulation (PacBio & ONT) | LRGASP consortium / GENCODE v38 (`GRCh38`) | Genome-wide PacBio 2-fold CV, 12-cell Truncation × Annotation-Jitter phase diagram, realistic ONT chr1–8 |
| Human WTC11 & biological SIRV Set 4 | ENCODE (`ENCSR507JOF`, `ENCSR673UKZ`, `ENCSR392BGY`, `ENCSR731MFY`, `ENCSR154RVC`, `ENCSR967FTZ`); Lexogen SIRV Set 4 | Orthogonal CAGE/PolyASite validation, WTC11 cross-platform cohort, 4-sample SIRV cohort comparison |
| Contemporary 3-platform human UHRR | ONT Open Data (`SQK-PCB114-24` R10.4.1 cDNA rep 1–2, `SQK-RNA004` direct RNA); PacBio Vega Kinnex UHRR (rep 1–2) | Orthogonal PolyASite/replicate concordance, 3-platform cohort, endogenous TUSCO & masked TUSCO-novel (46 genes) |
| SG-NEx human + spike-ins (6 libraries) | Singapore Nanopore Expression Project (`s3://sg-nex-data`: `HEYA8` cDNA/dcDNA/dRNA/PacBio, `H9` cDNA/dcDNA; SIRV E0/E2, Sequin Mix A v2) | Held-out real spike-in discovery, concentration accuracy, cross-protocol concordance, Oarfish factorial, whole-library scaling |
| Held-out 180-gene & 85-gene simulations | Generated via `python/revision_simulate.py` on held-out multi-isoform human genes | Held-out structural/abundance accuracy, Oarfish 0.14.0 3×4 factorial, conditional profile-likelihood intervals & ambiguity families |
| Cross-species benchmarks | GENCODE vM39 (`GRCm39`, *Mus musculus* simulated + real PacBio FLNC / ONT R10 cDNA / ONT RNA004 dRNA); Ensembl `GRCz11` (*Danio rerio*); Ensembl `BDGP6.54` (*Drosophila melanogaster*) | Zero-shot cross-species guided & pure *de novo* generalization, in-sample self-withholding prior |
| Orthogonal annotations | TUSCO (`tusco_human.tsv`), PolyASite 2.0, WTC11 CAGE peaks | Ground-truth single-isoform controls and orthogonal 5'/3' boundary validation |

## Mapping figures and tables to scripts

| Paper item | Benchmark / generator script |
|---|---|
| **Figs. 1–6** (method schematics) | `figures/make_vector_diagrams.py` |
| **Fig. 3c** (optimization trajectory) | `figures/make_subpanel_figures.py` |
| **Fig. 7a–c** (12-cell Truncation × Annotation-Jitter phase diagram) | `scripts/phase_diagram/` (`build_offsets.py`, `build_reads.py`, `jitter_prob.py`, `run_marlin_bayes.py`, `run_competitors_pd.py`, `score_pd.py`, `aggregate_bayes.py`) |
| **Fig. 7d, Table 1** (genome-wide LRGASP PacBio 2-fold CV) | `scripts/run_r4_2_dev_gate.py`, `python/eval_gtf.py` |
| **Fig. 7e, Table S1** (realistic truncated ONT chr1–8, all 4 tools) | `scripts/run_r4_2_dev_gate.py`, `scripts/retime_isobath_011_and_bambu_gaps.py` |
| **Table S2** (4-sample biological SIRV cohort vs. Bambu, StringTie3, IsoQuant) | `scripts/run_sirv_cohort_competitors.py` |
| **Fig. 8a–f, Table 2, Table S3** (3-platform human UHRR, TUSCO & TUSCO-novel) | `scripts/run_tusco_uhrr.py`, `scripts/run_r4_2_dev_gate.py`, `scripts/retime_isobath_011_and_bambu_gaps.py` |
| **Table S4** (independent UHRR rep 2 & 85-gene replication) | `scripts/run_r4_2_blinded_verification.py` |
| **Fig. 9a–b, Table 3** (held-out 180-gene simulated transcriptome) | `scripts/run_r4_1_sim_r2_holdout.py`, `scripts/run_r4_2_post_unblinding_check.py` |
| **Fig. 9c–d, Table 4** (SG-NEx 6-library holdout & whole-library runtime) | `scripts/run_r4_1_sgnex_holdout.py`, `scripts/run_r4_2_post_unblinding_check.py`, `scripts/retime_isobath_011_and_bambu_gaps.py` |
| **Fig. 10, Fig. S1, Table S10** (end-to-end scaling & solver optimization) | `scripts/retime_isobath_011_and_bambu_gaps.py`, `figures/make_subpanel_figures.py` |
| **Fig. 11a, Table S5** (Oarfish 0.14.0 3×4 quantification factorial) | `scripts/run_oarfish_014_factorial.py` |
| **Fig. 11b–d, Table 5, Tables S6–S8** (pure *de novo*, cross-species, self-withholding, prior ablations) | `scripts/prepare_cross_species_data.py`, `scripts/run_denovo_dev_bench.py`, `scripts/run_cross_species_bench.py` |
| **Table S9** (conditional 95% profile-likelihood intervals & ambiguity families) | `scripts/eval_intervals_and_families.py` |
| **Embedded structural priors** (36-feature guided & 20-feature annotation-free GBDTs) | `scripts/train_gbdt_prior_multi.py`, `scripts/train_denovo_gbdt_prior.py` |
| **All quantitative plot panels (Figs. 3c, 7–11, S1)** | `figures/make_subpanel_figures.py` |

## Repository layout

- `python/` — core evaluation, structural matching (`transcript_matching.py`, `eval_gtf.py`),
  quantification metrics (`eval_quant.py`, `quant_utils.py`, `revision_simulation_metrics.py`),
  interval coverage (`interval_coverage.py`, `revision_interval_metrics.py`), simulation generator
  (`revision_simulate.py`), and unit tests (`test_*.py`).
- `scripts/` — end-to-end benchmark runners, GBDT prior training scripts, and `scripts/phase_diagram/`.
- `figures/` — standalone Python scripts generating every vector schematic (`make_vector_diagrams.py`)
  and quantitative plot panel (`make_subpanel_figures.py`) used by `isobath-paper`.
- `docs/` and `reports/` — historical engineering decision log and earlier ablation/diagnostic reports.

> **Note on historical cache identifiers:** Some benchmark scripts in `scripts/` retain pre-release
> workspace directory names (such as `marlin_r4_*` and `revision_r4`) from before the software was
> renamed to `isobath`; all published numbers correspond to `isobath` (`v0.1.1`) as documented in
> `isobath-paper`.
