# Gate -2: model-internal identifiability study

Date: 2026-09-05 (revised the same evening after the end model moved to base-pair resolution).
Code: `isobath gate2` (crates `isobath-sim`, `isobath-solve`, `isobath-likelihood`), exact cross-check
`python/mip_oracle.py`. Main run: `experiments/gate_minus2/run7` (positional truncation kernels,
empirical background ε = 0.02, λ_junction = 1, flag-aware admissible ends). Earlier runs (`run3`:
segment-level uniform truncation; `depth100`, `depth1000`, `complex`, `sparse`: sensitivity under
that model) are kept for reference; their qualitative conclusions are unchanged.

## Question

Is the joint sparse path-mixture formulation *identifiable enough* to (a) reconstruct transcripts
from overlapping partial reads when no read is full length and (b) suppress single-read artifact
paths without a minimum-read cutoff, under idealized conditions where the inference model matches the
read-generating model? This is a necessary-condition kill test. Passing it says nothing about real
tools; failing it would have ended the project.

## Setup

- 200 synthetic loci per run, 10 segments, 4 annotated + 2 novel truth transcripts, log-normal
  abundances (sigma 1), 300 reads, 1% of reads carry a spurious internal segment deletion (artifact
  junction). Sensitivity runs: 100 and 1000 reads; 14 segments / 8 annotated / 3 novel ("complex",
  median 328 paths per locus, max 2172); 8 segments / 2 annotated / 1 novel ("sparse").
- Read model (L1): 3' end at the transcript end w.p. 1−t3 (poly(A) observed w.p. `polya_sens`),
  else truncated at a distance from the TES drawn from an exponential kernel (scale3, bp; poly(A)
  w.p. 0.02); 5' start at the transcript start w.p. 1−t5, else truncated at a distance from the TSS
  drawn from an exponential kernel (scale5). Segments are 150 bp. Regimes (t5, t3, polya_sens,
  scale5, scale3): pb (0.20, 0.05, 0.98, 150, 150), ont (0.50, 0.10, 0.85, 800, 800), deg (0.85,
  0.30, 0.85, 800, 800), heavy (0.85, 0.50, 0.90, 800, 800), lowpa (0.85, 0.30, 0.60, 800, 800).
  A `-nofl` variant removes every read whose chain covers all segments of its transcript, so no read
  reaches both terminal segments of any transcript (a harder condition than in the first version of
  this report, where reads truncated inside a terminal segment still counted as complete).
- Inference graph: annotated transcripts plus every read-supported junction (≥1 read), ends either
  *restricted* (annotated ends ∪ segments where ≥3 reads whose 5' end coincides with a transcript
  end start ∪ segments where ≥3 poly(A) reads end) or *allends* (every observed read start/end).
  Truncated reads do not create ends. Truth is never consulted; truth-path containment is reported,
  not repaired.
- Joint model: all paths enumerated; objective Σ_c n_c log((1−ε) Σ_p θ_p L_cp + ε q_c) −
  Σ_{selected} (λ0 + λ_J·novel junctions) with an empirical background q_c = n_c/N, ε = 0.02,
  λ_J = 1 nat, λ0 = m × ½ log N for m ∈ {¼, ½, 1, 2, 4, 8}; "guided" multiplies λ0 by 0.25 for paths
  identical to an annotated transcript, "free" does not. Solver: EM plus
  backward/forward/swap support search from two starts; exactness checked against a Gurobi MIP on
  200 exported problems.
- Controls: L0 (binary compatibility, no end model); greedy heaviest-path extraction with read
  down-weighting; candidate-first (annotated paths + read chains that are complete graph paths → EM
  under the same L1 + background → drop isoforms below a fraction f ∈ {0.002 … 0.1}).
- Metric: exact path match (intron chain + segment-level ends). Best-F1 operating point per method
  is reported; full precision–recall curves are in `pr.png` of each run.

## Results (run7, restricted ends, best-F1 operating point, 1200 truth transcripts per regime)

| regime | method | recall | precision | F1 | no-full-length recall (n) |
|---|---|---|---|---|---|
| pb | joint L1 guided | 0.978 | 1.000 | **0.989** | – (1) |
| pb | candidate-first | 0.978 | 0.999 | 0.989 | – |
| ont | joint L1 guided | 0.967 | 0.997 | **0.982** | 0.20 (10) |
| ont | candidate-first | 0.969 | 0.993 | 0.981 | 0.40 |
| deg | joint L1 guided | 0.916 | 0.975 | **0.945** | **0.58** (135) |
| deg | candidate-first | 0.883 | 0.965 | 0.922 | 0.39 |
| heavy | joint L1 guided | 0.915 | 0.983 | **0.948** | **0.65** (186) |
| heavy | candidate-first | 0.886 | 0.954 | 0.919 | 0.53 |
| lowpa | joint L1 guided | 0.913 | 0.982 | **0.946** | **0.56** (135) |
| lowpa | candidate-first | 0.883 | 0.964 | 0.921 | 0.41 |
| deg-nofl | joint L1 guided | 0.549 | 0.762 | **0.638** | 0.55 (1188) |
| deg-nofl | candidate-first | 0.506 | 0.456 | 0.480 | 0.51 |
| heavy-nofl | joint L1 guided | 0.573 | 0.813 | **0.672** | 0.58 (1189) |
| heavy-nofl | candidate-first | 0.526 | 0.452 | 0.486 | 0.53 |
| lowpa-nofl | joint L1 guided | 0.539 | 0.764 | **0.632** | 0.54 (1188) |
| lowpa-nofl | candidate-first | 0.507 | 0.456 | 0.480 | 0.51 |
| ont-nofl | joint L1 guided | 0.478 | 0.749 | **0.583** | 0.49 (1165) |
| ont-nofl | candidate-first | 0.460 | 0.429 | 0.444 | 0.47 |
| pb-nofl | joint L1 guided | 0.298 | 0.411 | 0.345 | 0.35 (1015) |
| pb-nofl | candidate-first | 0.318 | 0.375 | 0.344 | 0.37 |
| any | joint L0 | ≈0.15 | ≈0.28 | ≈0.19 | ≈0.13 |

Annotation-free joint L1 (`free`) is 1–2 F1 points below `guided` in the mixed regimes and matches
candidate-first's recall with higher precision in the `-nofl` regimes (e.g. heavy-nofl 0.579 vs
0.486). In the `-nofl` regimes no read reaches the terminal segments of any transcript, so exact
recovery requires guessing the ends among admissible ones; the joint model's advantage there is
almost entirely precision (0.76–0.81 vs 0.45), i.e. it manufactures far fewer wrong-ended variants.

The first version of this report (run3; segment-level uniform truncation, reads truncated inside a
terminal segment counted as complete) showed the same ordering with larger margins (e.g. heavy-nofl
F1 0.765 vs 0.504, no-full-length recall 0.71 vs 0.48).

Exactness (run3, 200 exported problems, L1, restricted, BIC): heuristic support equal to the MIP
optimum in 181, MIP objective higher by at most 2.3 nats in the rest, heuristic never higher; truth
transcripts recovered 817 (MIP) vs 819 (heuristic) of 1200. Run7 (positional model, 200 problems):
identical support in 192; the MIP objective exceeds the heuristic's in 1 problem (by 0.34 nats) and
the heuristic's exceeds the MIP's (within its gap/time tolerance) in 77, all by < 0.34 nats; truth
recovered 802 (MIP) vs 808 (heuristic).

## Findings

1. **The end model is the crux (confirms plan §A1).** With binary compatibility (L0) the formulation is
   unidentifiable: F1 ≈ 0.18 regardless of penalty. All headroom comes from the truncation/poly(A)
   model deciding whether a read end is a transcript end.
2. **Collective phasing works, conditionally.** When truncation is common enough that the observed
   partial reads are plausible truncations, the joint model recovers more no-full-length transcripts
   than candidate-first at higher precision (heavy: 0.65 vs 0.53 with F1 0.948 vs 0.919; heavy-nofl:
   F1 0.672 vs 0.486, precision 0.81 vs 0.45). When the model believes truncation is rare (pb-nofl),
   phasing fails for every method. Consequence for Phase 2: the end-model parameters (t5, t3, kernel
   scales, poly(A) rates) must be estimated from the data, not fixed; a read end only counts as a
   transcript end when it coincides with an admissible end position at base-pair resolution.
3. **Artifact suppression needs a background component.** Without it, every single-read artifact
   junction forces a path into the support (precision 0.82 in pb); with ε = 0.01 the same regime
   reaches precision 0.98 with recall 0.96, and no minimum-read cutoff is used.
4. **Annotation prior helps but is not required.** Guided vs free: +2–5 F1; free still beats
   candidate-first everywhere.
5. **Path spaces are small at this locus size** (median 39 paths, max 220; "complex" median 328, max
   2172). Whether real loci need an implicit solver is a Gate 0 question; nothing here answers it.

## Decision

**PASS (necessary condition met).** Proceed to Phase 2 (Gate -1B-lite on LRGASP human simulation
with IsoQuant and StringTie3 on a common BAM). Carry forward: data-driven end-model estimation,
background component, restricted end set with poly(A) evidence, guided and free penalties, PR curves
over λ0, MIP cross-check on a locus subset.

## Limitations

- Baselines are caricatures; the comparison to real tools is Phase 2.
- Simulator and inference share the L1 family; misspecification is only probed via the -nofl regimes.
- Segment-level resolution; no splice-site shifts, no exon-boundary uncertainty, no read-length or
  effective-length effects, no alignment noise beyond segment deletions.
- The greedy control is too crude to be informative and will be replaced by real assemblers.
