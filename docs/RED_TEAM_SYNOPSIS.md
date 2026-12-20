# Isobath: synopsis for adversarial review

*Written 2026-09-11. Audience: an agent or reviewer asked to attack this work before submission.*

Your job is to break this, not to confirm it. The most useful thing you can do is find a result that
is wrong, a comparison that is unfair, or a claim the evidence does not support. Several such
problems have already been found and fixed by exactly this kind of scrutiny; §8 lists the ones that
recur, because the same mistakes keep reappearing in new forms.

---

## 1. What the method claims to do

Long-read RNA sequencing is meant to observe whole transcripts, but most reads are partial. In the
Nanopore simulation used here, 18% of reads carry the complete intron chain of the molecule they came
from, and 83% of expressed transcripts have no read spanning them end to end. Existing tools respond
by choosing transcript structures first, by assembly or by selecting annotation entries, and
estimating abundances afterwards conditional on that choice.

Isobath treats the two as one problem. Per locus it builds a splice graph whose paths are the
admissible transcripts and fits a sparse mixture over those paths in which each read is a *truncated*
observation, under an explicit model of where truncation occurs and which transcript ends are
admissible. Choosing the support of that mixture is penalized maximum likelihood; the abundances are
the mixture weights of the chosen support.

Three claims follow, and each is a place to attack.

1. The truncation likelihood, not a parsimony rule, is what decides whether a set of partial reads
   implies one long transcript or several short ones.
2. The path space is never enumerated. A dynamic program returns the exact maximizer of the
   likelihood gradient over all paths, and column generation on top of it materializes at most 0.12%
   of the path space on loci with up to 10^18 paths.
3. The method reports which transcripts the data distinguish individually, which are only
   distinguishable as a family, and an abundance interval for each.

---

## 2. The model, in enough detail to attack

**Locus and graph.** `crates/isobath-locus/src/lib.rs`. Loci are maximal clusters of annotated
transcripts overlapping on one strand, so loci on a strand are disjoint. Segments are the maximal
exonic intervals between candidate boundaries; edges are annotated junctions plus read-supported ones
passing a permissive filter. Admissible transcript ends are annotated TSS/TES, plus clustered read
ends passing count and fraction thresholds, plus 3' ends with poly(A) soft clips.

**Read classes.** `crates/isobath-reads/src/lib.rs`. Each alignment becomes an intron chain over
segment ids plus flags: poly(A), whether each end coincides with an admissible transcript end, and
binned offsets (20 bp) of the ends inside the terminal segments. Identical observations collapse into
a class with a count. Classes also carry alternative chains for ambiguous junction placement and for
junctions that may be alignment error.

**Likelihood.** `crates/isobath-likelihood/src/lib.rs`. `L_cp` is the probability of class `c` given
transcript `p`: compatibility (the class chain must be a contiguous subpath) times 5' and 3'
truncation terms with fitted rates and positional kernels, times poly(A) agreement, divided by
length-dependent normalizers.

**Background.** A class-uniform background absorbs everything the transcript component cannot
explain. The measure matters: a class-uniform `q_c` is a saturated model and cost 40 F1 points on
Nanopore; the shipped measure is span-k, `q_c ∝ 1/(#chains)` weighted by span and poly(A) rate.

**Objective.** Maximize `Σ_c n_c log((1−ε) Σ_{p∈S} θ_p L_cp + ε q_c) − Σ_{p∈S} π_p` over support `S`
and weights `θ` on the simplex, with `π_p = λ0 + λ_J J_p`, `λ0 = m·½·log N`.

**Pricing and column generation.** `crates/isobath-solve/src/pricing.rs`, `colgen.rs`. Frank-Wolfe over
the simplex; the linear-maximization oracle is a dynamic program over the product of the splice graph
with an Aho-Corasick automaton built from the observed chains. States are
`(segment, automaton state, anchored?, novel junctions, prefix length)` with an exact dominance rule.
`isobath check-pricing` validates it against exhaustive enumeration: 900/900 exact.

**Identification.** `crates/isobath-solve/src/lib.rs::identify`. Each candidate is tested by the drop
in log-likelihood when it is removed and the rest refit; identified if that exceeds `Δ = ½ log N`
*and* at least one read is compatible with it and no other fitted candidate. Non-identified
candidates sharing posterior read mass are grouped into families reported with a representative.
Novel calls must also hold a minimum share of locus abundance (`--novel-min-theta`, default 0.01).

**Reporting.** Three call sets: identified only (`-id`), plus family representatives (`-rep`, the one
evaluated), all family members (`-fam`). Reported transcript ends are re-estimated from the reads
assigned to the selected path (§7).

---

## 3. Code map

Workspace at `/scratch1/txp-discovery-recomb2027` (public mirror: `COMBINE-lab/isobath`).

| crate | what to look at |
|---|---|
| `isobath-graph` | splice graph, paths, path counting/enumeration |
| `isobath-reads` | BAM/GTF input, read features, `collapse()` into classes |
| `isobath-locus` | `build_locus`, end clustering, admissible ends, read snapping |
| `isobath-likelihood` | `LikMatrix::build`, truncation kernels, `EndModel` |
| `isobath-solve` | `em_fit_fixed`, `select_forced`, `identify`, `pricing`, `colgen`, `certify` |
| `isobath-sim`, `isobath-eval` | synthetic loci; matching and scoring |
| `isobath` | CLI: `build-loci`, `solve-loci`, `check-pricing`, `check-certificate`, `check-truth` |

Highest-risk code, in the reviewer's order of interest: `isobath-locus::build_locus` (admissible ends
and snapping decide what is representable at all), `pricing::price_k` and `prune` (correctness of the
oracle), `solve::identify` (every reported call passes through it), `em_fit_fixed` (numerically
delicate; see §8).

---

## 4. Data

All under `/scratch1/txp-discovery-recomb2027/data`, ~140 GB.

| id | path | what | truth |
|---|---|---|---|
| simulation | `data/lrgasp/human_simulation` | LRGASP human PacBio + Nanopore | per-read truth, truth GTF, novel-isoform list |
| spike-ins | `data/sirv` | SIRV Set 4 in the WTC11 libraries | 69 isoforms known by construction |
| real | `data/wtc11` | the same WTC11 libraries, whole transcriptome | none; orthogonal evidence only |
| references | `data/refs` | GRCh38 primary, GENCODE v38 basic | |

Orthogonal evidence for the real data is in `data/wtc11/orthogonal`: `cage_peaks.bed` (139,285
intervals supported in ≥2 of six WTC11 CAGE libraries) and `polya_sites.bed` (PolyASite 2.0, 569,005
clusters).

Annotation regimes for the spike-ins are in `data/sirv/ann`: complete, insufficient (40% of isoforms
withheld), over-annotated (decoys added).

---

## 5. Evaluation suite

Python under `python/` (run with `uv run python`, never system python). Each script's docstring states
what the measurement is for and why it is built that way; read those before the code.

| script | measures |
|---|---|
| `eval_gtf.py` | intron-chain and full (ends within tolerance) precision/recall/F1, by stratum |
| `eval_quant.py` | abundance accuracy vs per-read truth: matched, all-expressed, and common-to-all-methods views |
| `eval_real.py` | corroboration on real data by CAGE, poly(A) and cross-platform replication |
| `eval_quant_real.py` | abundance agreement between platforms of one sample |
| `end_accuracy.py` | end placement vs truth, paired on transcripts all methods report |
| `end_accuracy_real.py` | distance from each reported end to the nearest orthogonal site, paired |
| `novel_end_tradeoff.py` | discovery and end placement scored jointly, swept over end tolerance |
| `junction_support.py` | read-level junction counts from raw BAMs, independent of any method |
| `identifiability.py` | upper bound on what any method could achieve, per evidence stratum |
| `bootstrap_ci.py` | confidence intervals for accuracy differences, resampling loci |
| `sirv_discovery_pr.py`, `sirv_ndr_curve.py` | spike-in discovery, sweeping each method's own knob |
| `interval_coverage.py` | coverage of the reported abundance intervals |

Pipelines under `scripts/`: `gate1_genomewide.sh` (simulation, all methods), `sirv_prepare.sh` /
`sirv_run.sh` / `sirv_eval.sh` / `sirv_bambu_ndr.sh` (spike-ins), `wtc11_prepare.sh` / `wtc11_run.sh`
(real), `benchmark.sh` (runtime and memory), `solve_bench.sh` (timed solver runs).

`env/env.sh` sets paths; source it first. **Never write outputs to `/tmp`** — it is a small shared
volume and filling it disables the shell. Use `cache/` under the project root.

---

## 6. Current results

Simulation, whole transcriptome, intron chain, against four tools on identical alignments: PacBio F1
0.964 (best competitor 0.941), novel recall 0.800 at precision 0.938; Nanopore F1 0.847, tied with
Bambu, novel recall 0.192 at precision 0.577 against Bambu's 0.084 at 0.262.

Spike-ins, sweeping each method's own knob: best F1 on the withheld isoforms 0.792 against Bambu's
0.684 (PacBio) and 0.596 against 0.378 (Nanopore). Bambu saturates at 13 and 7 of 25.

Real whole transcriptome: abundance estimates reproduce between independent preparations of one
sample to a median 1.31-fold difference, against 2.08 for the next method. Cross-platform novel
junction corroboration 0.479, second to Bambu's 0.528.

Runtime: 105 s on 16 threads with 0.3 GB peak, against StringTie3's 97 s and 0.6 GB, and 589-954 s
for Bambu and IsoQuant.

---

## 7. The end-placement gap, and what closed it

This is the most recently worked area and the one most worth re-checking.

**Symptom.** Bambu placed novel transcript ends exactly right 98.2% of the time on the PacBio
simulation; isobath managed 5.1%.

**Three wrong diagnoses, each disproved by measurement.** A prior favouring annotated ends
(`--lambda-end`) does nothing, because a penalty can only choose among ends that exist. Relaxing the
admissibility thresholds makes end accuracy slightly *worse*. And the theory that Bambu only reports
transcripts it observed end to end, and so gets their ends for free, is false: it is at 0.981 on
transcripts *not* spanned by two reads.

**Actual cause.** An admissible transcript end is shared across a locus. Two transcripts whose true
ends differ by less than the clustering window are handed the same coordinate. Among novel calls whose
5' end was wrong, 69% reported a coordinate another isobath transcript also reported; for Bambu that
figure is 8.5%, below its own baseline.

**Two fixes, both at reporting time, neither touching the graph or the fit.** First, a cluster is
reported at its best-supported position rather than the anchor of its best window; moving the *graph*
onto the mode was tried and costs 1.4 F1 points. Second, once a path is selected its ends are
re-estimated from the reads assigned to it, using the 20th and 80th percentile order statistics Bambu
computes per read class (`refine_from_reads` in `crates/isobath/src/solve_loci.rs`).

**Result.** Novel end accuracy on the simulation: exact 5' 0.640 → 0.979 (Bambu 0.982), exact 3'
0.528 → 0.709 (Bambu 0.703), on 4,976 novel transcripts against their 3,223. Discovery unchanged:
intron-chain F1 0.9645 → 0.9643, novel precision identical, novel recall 0.8008 → 0.8012. On real
WTC11 data, novel 5' CAGE support 0.767 → 0.773 and 3' poly(A) support 0.781 → 0.798.

**Status.** The fix is committed and verified on both datasets. Not yet done: the paper's end-placement
section and Figure 4 still carry pre-fix numbers, and the Nanopore side has not been re-measured.

**Attack this by asking:** does the order statistic behave on loci with few reads? Is the "anchored
class with the most reads" rule stable, or does it flip between near-tied classes? Does it degrade
when the dominant class is truncated rather than full length? The real-data gain is much smaller than
the simulated one — is the simulated gain partly an artifact of the truth ends being annotation
coordinates?

---

## 8. Failure modes that keep recurring

Every one of these produced a wrong claim at least once in this project.

1. **Simulation-only improvements.** The simulator draws transcripts from the annotation, so their
   true ends *are* annotated ends and copying the annotation is right by construction. Three separate
   end-related changes looked good on simulation and did not transfer. Its fitted background weight is
   0.033 against 0.147-0.219 on real libraries: it is an easier and differently shaped problem.
2. **Comparisons confounded by how many transcripts a method reports.** End-support rates, matched
   quantification correlations and novel-call precision are all sensitive to volume. Volume-match, or
   score on a common set, or sweep each method's own knob.
3. **Comparing default operating points.** Bambu reports nothing novel on the spike-ins at its
   defaults, because its discovery-rate calibration needs 50 read classes per label and SIRV has seven
   genes. Sweeping the knob is the only fair comparison.
4. **Panel-size artifacts.** Enabling column generation changes which loci are in the evaluation panel;
   comparing configurations across different panels is invalid.
5. **Floating-point order.** Reordering a sum of a few dozen terms in the EM normalizer moved one
   transcript of 97,549 in and out of the selected support. Bit-identity is the right bar for changes
   that should be behaviour-preserving.
6. **Tie-breaking.** `Iterator::max_by_key` returns the *last* maximum; a hand-written `>` scan keeps
   the first. Six loci changed hands.
7. **Metrics that measure the wrong thing.** Spearman on abundances measures ordering and hides
   magnitude errors of 30%. Exact-base end agreement rewards emitting annotation coordinates.

---

## 9. Reproducing

```sh
source env/env.sh                  # paths; cargo target and caches under /scratch1
cargo build --release              # binary at $CARGO_TARGET_DIR/release/isobath
cargo test --release               # 15 suites
isobath check-pricing --loci <jsonl> --out check.tsv     # oracle vs exhaustive enumeration
```

The decision log at `docs/decision_log.md` records every decision with its numbers, including the
rejected ones, in date order. Read its last entries first; it is the fastest way to learn what has
already been tried and what it cost.
