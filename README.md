# Reproducing the Isobath paper

Everything used to produce the results in
[`isobath-paper`](https://github.com/COMBINE-lab/isobath-paper): the run scripts, the evaluation code,
and the written analyses behind each figure and table. The method itself lives in
[`isobath`](https://github.com/COMBINE-lab/isobath).

## What you need

| | |
|---|---|
| Isobath | built from the `isobath` repo; the scripts expect `$CARGO_TARGET_DIR/release/isobath` |
| Python | 3.12 via [`uv`](https://docs.astral.sh/uv/); `cd python && uv sync` |
| Aligner and utilities | minimap2 2.31, samtools, gffcompare |
| Compared methods | StringTie 3.0.3, IsoQuant 4.0.0, Bambu 3.12.1 (R 4.5.3), LRAA 0.17.7 |

`env.sh` sets the paths the scripts assume, including cache and target directories. Edit the root at
the top of it; every cache is deliberately kept off the system temp volume, which is small and shared.

Each analysis is a Python script under `python/` with its rationale in the module docstring — what the
measurement is for and why it is constructed that way, not just how to call it. Start there.

## Datasets

| id | what | why |
|---|---|---|
| LRGASP human simulation | PacBio and Nanopore, per-read truth | the only source of complete truth; note its artefact mass is far below real libraries |
| SIRV Set 4 spike-ins | 69 isoforms known by construction | real reads with real truth, at seven genes |
| WTC11 whole transcriptome | the same libraries the spike-ins come from | real data at genome scale, no truth |

The spike-in and whole-transcriptome data are the same reads, so the controlled and the realistic
results describe one experiment.

## Pipelines

```sh
# Simulation: alignment, locus construction, all methods, evaluation.
bash scripts/gate1_genomewide.sh

# Spike-ins: three annotation regimes (complete, insufficient, over-annotated).
bash scripts/sirv_prepare.sh && bash scripts/sirv_run.sh && bash scripts/sirv_eval.sh
bash scripts/sirv_bambu_ndr.sh        # Bambu swept over explicit novel-discovery rates

# Real whole transcriptome.
bash scripts/wtc11_prepare.sh && bash scripts/wtc11_run.sh

# Runtime and peak memory, every method on identical input.
bash scripts/benchmark.sh
```

## Evaluation without truth

The whole-transcriptome data has no truth, so accuracy there is bounded rather than measured, by
agreement with evidence no method saw while calling: replication across platforms of the same
biological sample, CAGE peaks for transcription start sites, and the PolyASite atlas for 3' ends.
Rates are reported separately for each method's annotated and novel calls, so a method's own annotated
calls act as its internal reference and methods reporting very different numbers of transcripts stay
comparable. See `python/eval_real.py` and `python/junction_support.py`.

## Analyses

`reports/` holds the written analysis behind each result, including the negative ones. Three worth
reading before trusting any single number:

- `sirv_discovery.md` — why Bambu reports no novel transcript on spike-ins at its defaults, and why every method has to be swept over its own knob rather than compared at one operating point
- `wtc11_real.md` — corroboration on real data, and the one result that goes against us
- `benchmark.md` — runtime and memory, and where the time actually goes

`docs/decision_log.md` is the running record: every decision, the numbers behind it, and the
approaches that were measured and rejected.
