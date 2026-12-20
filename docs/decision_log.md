# Decision log

## 2026-09-05: plan approved, Phase 0 started
- Approved plan: `docs/project_plan.md` (critique + phased plan). Original document kept as
  `docs/original_plan_2026-09-05.md`.
- Rust is the main tool language from day one; Python only for the MIP oracle, evaluation glue, plots.
- Crate choices: see `docs/crate_manifest.md`.
- Gate order revised: Gate -2 (synthetic identifiability) precedes any real-data work.
- Gurobi 12.0.3 module chosen for the exact oracle (gurobipy 13.0.3 wheel installed in `python/`;
  license via campus token server, must be tested with `module load gurobi/12.0.3`).
- Assumed RECOMB 2027 deadline: mid-November 2026 (unconfirmed).

## 2026-09-05: Gate -2 PASS (necessary condition)
- Report: `reports/gate_minus2.md`. Joint L1 model beats the candidate-first control in every
  correctly specified regime (e.g. heavy-nofl F1 0.765 vs 0.504; no-full-length recall 0.71 vs 0.48
  at precision 0.83 vs 0.54). L0 (no end model) is unidentifiable (F1 ≈ 0.18).
- Heuristic solver equals the exact Gurobi optimum on 181/200 problems, never exceeds it, max gap 2.3
  nats; aggregate truth recovery identical.
- Design consequences carried into Phase 2: (1) end-model parameters must be estimated from data
  (misspecified regimes fail for every method); (2) background/artifact component ε is mandatory;
  (3) restricted end set with poly(A) evidence; (4) report PR curves over λ0.
- Deviation from plan: Gate -2 problem export uses JSON, not Parquet (locus-sized problems).

## 2026-09-05: common-BAM aligner settings (Mode A)
- LRGASP human PacBio simulated reads are unoriented (half map reverse). Per-read truth on 3729
  reads: `minimap2 -ax splice:hq -uf` placed only 75.8% of junctions exactly, `-ub` 99.8%.
  Frozen setting: `-ax splice:hq -ub --secondary=no --MD -Y` (manifest
  `experiments/manifests/lrgasp_human_pacbio_common_bam.txt`). With `-ub`, minimap2's `ts` tag is
  read-relative (`ts:+` = transcript on the read's strand); `build-loci` defaults accordingly.
- ONT simulated reads: `-ax splice -ub -k14` (same rationale; to be validated with per-read truth).

## 2026-09-05: Phase 2 interim findings (LRGASP human PacBio, Mode A)
- Dataset facts: 10.0M primary reads; 97.2% of expressed multi-exon truth transcripts have ≥1
  full-length read; 90% of reads carry the exact chain of their source; 21% of reads come from the
  6,228 artificial novel isoforms. Of the 1,277 truth transcripts without a full-length read, 55% have
  no read consistent with their own intron chain (micro-introns, alternative annotated donors 1-2 bp
  apart with ambiguous junction placement): the PacBio "no-full-length" stratum is not a phasing test.
- ONT sim: 30M reads, 95% junction-exact, only 18% full-chain, 17% start within 50 bp of the TSS.
  This is the partial-read regime; Gate -1B on ONT and Gate -1C (in-silico truncation) carry the
  phasing hypothesis.
- Bugs found and fixed in the locus builder: (1) `-uf` alignment misplaced junctions for reverse
  reads → `-ub`; (2) reads at annotated splice sites were snapped onto better-supported novel sites
  a few bp away → keep annotated/supported sites, snap only weak ones (truth-in-graph 94.9% → 97.1%,
  novel 65% → 81%); (3) read ends a few bp short of a TES counted as internal → snap read ends to
  admissible ends within 50 bp; (4) end-model estimator inflated by unannotated isoforms → use
  annotated ends only.
- Model changes: constant background (ε=0.01, q=1e-4) made every rare read class earn a path
  (BIC λ0 ≈ 3 nats vs 13.8 nats per background read) → empirical background q_c = n_c/N, ε=0.02;
  λ_junction = 1 nat.
- First held-out panel result (2,973 loci, intron-chain match): StringTie3 P 0.940 / R 0.904 / F1
  0.921; oracle λ8 guided P 0.845 / R 0.941 / F1 0.891 (recall higher, precision lower, 2× more
  predictions). FP composition: 58% fragments of true chains (degraded 5' ends forming ≥3-read start
  clusters accepted as TSS), 40% annotated junctions shifted 1-2 bp from the expressed one.
  Responses: stricter start clusters (≥5 reads and ≥5% of locus reads), poly(A) end clusters ≥3
  reads and ≥1%, and the L2 ambiguity layer (read junction ↔ annotated junction shifted ≤3 bp as
  weighted alternative chains). Evaluations pending.

## 2026-09-05 (late): Gate -1B-lite PacBio, model versions v6-v8 and the novel-recall signal
- Held-out panel, intron-chain match, best oracle operating point (λ8 guided): F1 0.903 (v6, bp end
  flags + L2) → 0.902 (v7, guided discount only for annotated-transcript identity) → 0.905 (v8,
  positional truncation kernels; estimated scale5 76 bp, scale3 1024 bp, t5 0.18). Bambu 0.932,
  IsoQuant 0.930, StringTie3 0.922.
- Decisive split by truth class: recall on artificial novel isoforms 0.90 (oracle, any λ) vs 0.54
  (Bambu), 0.50 (StringTie3), 0.48 (IsoQuant); on known transcripts 0.93-0.97 vs 0.97.
- The oracle's extra calls are supported by dozens of full-length poly(A) reads. Root cause found:
  when a 5' truncation leaves < ~30 bp of a short first exon, minimap2 soft-clips the remnant and the
  read appears to start exactly at the next acceptor; hundreds of such reads form a sharp start
  cluster that the model (correctly, given its inputs) reads as a TSS. Fix (v9): a read end with a
  ≥10 bp non-poly(A) soft clip is never a transcript-end observation and never contributes to an
  end cluster; end clusters at splice sites are rejected.

## 2026-09-05 (night): first Gate -1C result (PacBio, "nofl": all full-length reads of a random 50% of truth transcripts removed)
- Held-out panel, intron-chain recall on the targeted transcripts (oracle run with the v9 binary,
  i.e. before the clipped-end rule was narrowed): known targets StringTie3 0.85 / oracle λ0.5 guided
  0.83 / IsoQuant 0.74; **novel targets oracle 0.62 / IsoQuant 0.41 / StringTie3 0.39** (n = 707).
  Aggregate F1 still favours the guided tools (0.889 / 0.871 vs 0.815) because of the oracle's
  precision. Rerun with the final binary pending.
- ONT oracle (v8-era binary): estimated t5 0.90, t3 0.81, poly(A) sensitivity 0.06 (no tails in the
  ONT simulation), kernel scales ≈ 1.5 kb; 28% of loci exceed the 20k-path cap (a Gate 0 signal);
  novel truth in graph only 40%. Responses (v11): novel junctions need ≥ 0.2% of the locus's spliced
  reads; end-cluster thresholds are relative to the largest cluster in the locus.

## 2026-09-05 (late night): clipped terminal exons vs genuine novel starts
- Excluding every clipped read end on a splice site (v9/v10/v11) removed the artificial novel
  isoforms' genuine starts as well: their reads carry 5' clips (leading sequence that does not
  align) and their first exons often begin at annotated acceptors; novel truth in graph fell from
  0.80 to 0.55 and novel recall from 0.90 to 0.61.
- v12 rule: a clipped end on a splice site is a clipped terminal exon only if the clipped bases
  match the adjacent exon on the other side of an annotated/supported junction (≥ 80% identity over
  up to 20 bp of genome sequence, `build-loci --genome`); otherwise the end is a normal read end.
  End clusters are no longer rejected for sitting on a splice site; the per-read test decides.

## 2026-09-05 (late night): ONT v11 collapse and its cause
- ONT held-out panel (v11, intron chain): Bambu F1 0.881, StringTie3 0.848, IsoQuant 0.779, oracle
  0.36 (precision 0.41, recall 0.32; known-transcript recall 0.35 vs 0.95 for Bambu; novel recall
  0.51 vs 0.15 Bambu / 0.27 IsoQuant). 26% of loci exceed the 20k-path cap.
- Cause: 11% of ONT reads (per-locus median 8%, 10th percentile 24%) are incompatible with every
  truth path (junction errors; the alignment check gave 18% of reads with a wrong junction), while
  the background weight was fixed at ε = 0.02. The model is forced to invent paths for the rest.
  Tools simply discard inconsistent reads.
- Response (v13): uniform background q_c = 1/#classes with the weight ε estimated by EM per locus
  (capped at 0.5); the empirical background cannot have a free weight because the saturated model
  would absorb everything.

## 2026-09-05 (night): Gate 0 interim numbers
- See `reports/gate0_paths.md`. ONT: 26% of loci exceed 20k paths (37% of loci with ≥ 20 reads);
  among enumerable loci the oracle selects a median of 3 paths from a median of 2,009
  (|P|/|selected| ≥ 100 in 54%, ≥ 1,000 in 17%). PacBio: 2.5% above the cap, ratio ≥ 100 in 16%.
  Computational headroom exists on ONT-like data; the statistical gate remains the deciding one.

## 2026-09-05 (night): v12 and the remaining false positives
- v12 (genome-based clipped-exon test) restores novel truth in graph (0.80) and novel recall (0.91)
  at PacBio λ8 guided F1 0.902 (P 0.876, R 0.929). Of the 1,527 held-out FPs, 76% are fragments of
  true chains and 91% of those start or end at a read-derived (unannotated) end cluster with dozens
  of reads. Cause: single-linkage clustering of read ends chains the diffuse continuum of 5'
  truncation positions downstream of a TSS into one large pseudo-cluster that passes the relative
  threshold. Response (v14): peak-based clustering (mode ± 10 bp, iterated), which measures
  peakedness rather than diffuse mass.

## 2026-09-06 (00:30): Gate -1C with the v12 oracle, all three conditions (PacBio, held-out panel)
Targets = random 50% of truth transcripts; nofl = their full-length reads removed; trunc_deg /
trunc_heavy = their reads truncated in silico (p5 0.85, p3 0.3 / 0.5). Intron-chain recall:

| condition | targeted novel: oracle λ1-λ4 / StringTie3 / IsoQuant | targeted known: oracle / StringTie3 / IsoQuant | aggregate F1 oracle (best λ) / StringTie3 / IsoQuant |
|---|---|---|---|
| nofl | 0.70-0.76 / 0.38 / 0.40 | 0.52-0.67 / 0.85 / 0.74 | 0.77 / 0.89 / 0.87 |
| trunc_deg | 0.79-0.84 / 0.39 / 0.46 | 0.69-0.78 / 0.90 / 0.85 | 0.70 / 0.90 / 0.90 |
| trunc_heavy | 0.75-0.82 / 0.37 / 0.44 | 0.65-0.74 / 0.89 / 0.82 | 0.70 / 0.89 / 0.89 |

- The phasing hypothesis holds where annotation cannot help: on novel transcripts without
  full-length evidence the joint model roughly doubles recall. On known truncated transcripts the
  guided tools win by reporting annotated structures. Aggregate F1 is dominated by the oracle's
  precision (0.53-0.82; 16k-29k predictions), i.e. the same pseudo-cluster fragment problem,
  amplified by in-silico truncation; peak clustering (v14) addresses it.
- ONT v12 (empirical fixed background): still collapsed (F1 0.29); full-length stratum recall 0.88
  (comparable to tools) but no-full-length stratum 0.23 vs 0.82-0.88 for guided tools, which report
  annotated isoforms on partial evidence. A stronger annotation prior (guided factor 0) is added to
  the sweep for comparison; the uniform estimated background (v13) addresses the noise saturation.

## 2026-09-06 (02:30): v14 (peak-based end clustering, uniform estimated background, guided-prior sweep)
- PacBio held-out (intron chain): oracle λ8 with annotated paths unpenalised ("g0") P 0.908 /
  R 0.953 / F1 0.930 vs Bambu 0.931, IsoQuant 0.929, StringTie3 0.921, FLAIR 0.911, LRAA 0.890;
  novel recall 0.905 vs 0.54 (Bambu) / 0.68 (LRAA); known 0.961. Estimated ε = 0.005. Cost: novel
  truth paths in the graph fell to 0.35 (small novel end peaks rarely reach 5% of the dominant
  peak), so end-accurate ("full") F1 fell to 0.844 while chains stayed right. v15 replaces the
  relative rule by local-enrichment peak calling (peak ≥ 5× the read-end background per window
  within ±500 bp).
- ONT held-out: oracle best F1 0.44 (g0 λ8: P 0.62, R 0.34) vs Bambu 0.89, StringTie3 0.85,
  IsoQuant 0.78; novel recall 0.53-0.56 vs 0.23 / 0.45 / 0.33; full-length stratum 0.83 vs 0.87-0.91;
  no-full-length stratum 0.24 vs 0.90 (Bambu). 34% of loci exceed the path cap; ε = 0.06.
- Exactness on real loci (v14 PacBio, 100 exported problems with 11k-20k paths): identical support
  in 84; MIP better in 4 (max 2.1 nats; 40 problems hit the 600 s limit); heuristic never worse by
  more than 2.1 nats.
- Novel-structure calls on the PacBio held-out panel (v14; chains absent from the annotation, 1,749
  true novel chains): oracle λ8 g0 recall 0.971 at per-call precision 0.719 (3,960 calls, 2,725
  distinct chains); Bambu 0.588 / 0.867; LRAA 0.705 / 0.829; IsoQuant 0.541 / 0.876; StringTie3
  0.541 / 0.734; FLAIR 0.217 / 0.521. Known-structure calls are ≥ 0.997 precise for the oracle, so
  its false positives are almost entirely wrong novel chains (~1,100 at λ8).

## 2026-09-06 (15:30): v15 (local-enrichment peaks, 20 bp window)
- PacBio held-out: oracle λ8 g0 F1 0.927 (P 0.902, R 0.954), Bambu 0.930, IsoQuant 0.928,
  StringTie3 0.920; novel recall 0.907; novel truth in graph still 0.34 → the 20 bp peak window
  captures only ~54% of a start's reads (simulated 5' ends trail 0-80 bp downstream of the TSS,
  66% within ±25 bp, 84% within ±50 bp) and the downstream tail counts as background. v16: 50 bp
  window, background measured outside ±100 bp.
- ONT held-out: oracle F1 0.31 (worse than v14's 0.44; more admitted bulk end clusters → more
  fragments); Bambu 0.89, StringTie3 0.84, IsoQuant 0.76, LRAA 0.43, FLAIR 0.29; oracle novel
  recall 0.43 vs 0.17-0.46; no-full-length stratum 0.23 vs 0.88 (Bambu).
- Gate -1C (v15 oracle, λ8 g0): nofl F1 0.857 vs StringTie3 0.887 / IsoQuant 0.870, targeted
  novel recall 0.70 vs 0.38 / 0.41; trunc_deg F1 0.775 vs 0.90 (precision 0.70), targeted novel
  0.73-0.85 vs 0.39 / 0.46; trunc_heavy F1 0.781 vs 0.89, targeted novel 0.65-0.81 vs 0.37 / 0.45.
- Exactness (v15 PacBio, partial: the 600 s-per-problem MIP run was stopped after 4.5 h to free the
  pipeline): 83 problems (11k-20k paths), identical support in 73, MIP better in 2 (max gap 11.5
  nats), 26 hit the time limit. The v14 check (84/100 identical, gaps ≤ 2.1 nats) is the reference.

## 2026-09-06 (20:40): v16 and the frozen configuration
- v16 (50 bp peak window, background outside ±100 bp): PacBio λ8 g0 F1 0.923 (P 0.894, R 0.953);
  ONT 0.35. Novel truth in graph unchanged at 0.35: inside busy loci a minor isoform's start cannot
  be separated from the major isoform's truncation tail by local enrichment, and admitting more bulk
  end peaks reintroduces fragments on ONT. Negative result for v15/v16.
- Frozen configuration for the Gate -1B-lite decision = v14 (peak clustering with the 5%-of-largest
  peak rule, 20 bp windows, uniform background with estimated ε, genome-based clipped-exon test,
  L2 alternatives, positional kernels, guided prior sweep). The code default is restored to that
  rule (`--end-rule fraction`; `enrichment` kept as an option) and the model is rerun as v17 to
  confirm it reproduces v14.

## 2026-09-06 (evening): direction from the project owner
- Known-annotation recovery at ONT-level partial reads must reach the tools' level (reviewers will
  not accept 0.32 vs 0.95 on annotated isoforms). Two threads started: (1) a multi-agent study of
  how Bambu / StringTie3 / IsoQuant / LRAA include, assign reads to, and report annotated isoforms
  (sources cloned under env/src), plus an analysis of our ONT misses (median 65 reads each, all
  partial, Bambu recovers 2,280 of them) → one synthesized design for a commit-to-annotation vs
  discover decision; (2) a direct probe: annotated-transcript bonus (positive log-prior, 3/10/30
  nats) in the penalized objective, run on the frozen v14 loci for ONT and PacBio.
- v17 (committed code, default `--end-rule fraction`) reproduces v14 exactly on PacBio (λ8 g0
  P 0.908 / R 0.953 / F1 0.930; identical prediction counts). The frozen configuration is the
  repository default.

## 2026-09-07 (01:00–02:00): annotation-recovery study → identification layer (design and smoke test)
- Study output (`reports/annotation_recovery_study.md`, 13 agents): the ONT misses are not a
  penalty effect (λ barely matters; 91% of the Bambu-recovered misses gain ≤ 1e-6 nats even when
  forced into the λ8 g0 support at zero penalty). They are a background-measure effect: the
  class-uniform background q_c = 1/#classes is a saturated model (one atom per observed class) and
  is worth ε·q_c ≈ 4e-4 per read, while L1 spreads a 3–5 kb transcript's mass over ~(L/20)² start/end
  cells (≈ 1e-5–1e-4 per cell), so 74% of a missed transcript's compatible reads (94% of its unique
  reads) prefer the background at any θ. 85–90% of the missed known isoforms have ≥ 1 read whose
  chain is unique to them among the annotated paths (the "unique ≥ 1" rule alone is 0.960 precise
  at 0.887 recall on ONT); a secondary search miss (annotated paths outside the top-10 gradient
  shortlist) accounts for ~3%. Tools: Bambu keeps every annotated transcript in its EM and reports
  count > 0 (0.905 precise on ONT known calls; its zero-unique-read calls are ~0.56 precise);
  StringTie3 adds guides at zero cost; IsoQuant requires unique two-ended support; LRAA injects
  pseudo-reads and filters at 1% unique.
- Design adopted (synthesis "CtD-ID", judged best of three): keep the v14 search for candidate
  generation; add an identification layer on C = annotated paths ∪ selected paths under a
  background that is a density on L1's outcome space; identify a candidate iff the log-likelihood
  drop from removing it (rest refit) exceeds Δ = ½·log N; group non-identified candidates that
  share posterior mass into families with a joint LRT and an annotation-first representative; a
  novel end-variant contained in another candidate whose novel end is not confirmed by the
  truncation null is never a separate call; three GTF tiers (.id / .rep / .fam). The annotated
  bonus probe was superseded by this (the study shows a bonus cannot act while the measure is wrong).
- Implementation (commit 9293db7): `LikMatrix::with_span_noise` (q_c = 2/(B(B+1)) × poly(A) rate,
  optional 1/K chain factor), `LikelihoodModel::L0E`, forced candidates in the forward step
  (`select_forced`), `isobath_solve::identify` (per-candidate drop LRT, posterior-mass families,
  representative, refit on the reported set), empirical end-null calibration (observed / expected
  pile-up ratio at interior novel ends of single-isoform loci, (1−α) quantile), tiered GTFs,
  `identify.tsv` / `families.tsv` / `ends.tsv`; `eval_gtf.py --annotation` splits calls and truth
  into known / novel.
- Two facts from the first smoke run (first 1,500 ONT loci, 139 held-out panel loci) changed the
  synthesis's defaults:
  1. Re-estimating ε by free-ε EM under the plain span measure gives ε = 0.86: on ONT the L1
     positional model is barely better than a uniform density over positions (broad kernels,
     ~2× sub-normalisation from start > end configurations), so a chain-free background absorbs
     most reads. With the 1/K chain factor (span-k) the free-ε estimate is 0.096 ≈ the
     chain-inconsistent estimate 0.080: the measure that charges the background for the chain is
     the coherent one. Default = span-k with ε fixed at the chain-inconsistent estimate; the free-ε
     value is written as a diagnostic.
  2. Zero-unique-read annotated candidates identified by positional evidence alone are 28% precise
     at every LRT threshold (kernel misfit produces LRTs of 100–300 nats for unexpressed siblings).
     Identification therefore requires ≥ 1 read compatible with the candidate alone
     (`--min-unique 1`, "discrete" evidence); positional-only support is reported as a singleton
     family at the representative tier.
- Smoke result (139 ONT held-out loci, λ8 g0, intron chain): v14 F1 0.432 (known recall 0.317);
  layer .id F1 0.839 (known 0.957 precise / 0.853 recall; novel-call precision 0.37 vs 0.20, novel
  recall unchanged 0.44); .rep known recall 0.892 at 0.887; .fam 0.919 at 0.883; Bambu F1 0.874
  (known 0.919 / 0.950). The 26 remaining known misses all have LRT ≈ 0 and no unique read: the
  shared-evidence stratum (31% expressed among such candidates), which no evidence-based rule can
  recover. End-null calibration: the 95th percentile of observed/expected pile-up at interior peaks
  of single-isoform loci is 10 (ONT), i.e. truncation is far spikier than the exponential kernel.
- Runs launched on the frozen v14 loci (no rebuild): L1 = span-k, λ ∈ {2, 8}, priors free and g0,
  both datasets; ablations queued: class-uniform measure (negative control), plain span,
  no end confirmation, no discrete-evidence requirement, EBIC Δ.

## 2026-09-07 (02:15): L1 layer, ONT held-out panel (full)
- λ8 g0, span-k, Δ = ½·log N, ≥ 1 unique read for identification: -id P 0.907 / R 0.842 / F1 0.873
  (known-call precision 0.967, known recall 0.868, no-FL stratum 0.822; novel recall 0.527 at
  novel-call precision 0.418); -rep F1 0.867 (known recall 0.915 at 0.900); -fam known recall 0.928.
  Bambu 0.891 (known 0.905 / 0.948; novel 0.483 / 0.223); StringTie3 0.848; LRAA 0.817; IsoQuant 0.785;
  v14 0.439. Genome-wide (all loci): -id 0.835 vs Bambu 0.847, StringTie3 0.813. Forced annotated
  paths in the search alone: known recall 0.32 → 0.37. Zero-unique-read annotated candidates: 1,748
  in panel loci, 25% expressed, never identified by rule; 172 identified false known calls are
  junction-error-supported siblings (1 unique read: 0.86 precise; ≥ 2: 0.93–0.96).
- Interval coverage on the ONT smoke subset 0.49 (kernel misspecification; PacBio expected ≈ 0.9):
  ONT intervals are anti-conservative and will be reported as such.

## 2026-09-07 (02:30): L1 layer, PacBio held-out panel
- λ8 g0: -rep P 0.931 / R 0.954 / F1 0.942 (known 0.998 / 0.966; novel-call precision 0.621, novel
  recall 0.875); -id 0.935; -fam 0.933; Bambu 0.931; IsoQuant 0.929; StringTie3 0.921; v14 0.930.
  Genome-wide -rep 0.953 vs Bambu 0.941. Positional-only representatives are 98.7% precise on PacBio
  (624/632) — the opposite of ONT (38%). Novel recall loses 3 points (0.906 → 0.875): 47/48 lost novel
  truths are truncation-type variants of annotated transcripts merged into their container because
  the end-confirmation null is degenerate on PacBio (ratio* = 2,804; the kernel predicts ~0 reads
  far from the TSS, so every pile-up looks infinitely enriched and the 95th percentile is dominated
  by real ends).
- Consequence: whether positional evidence is admissible (and hence whether contained end-variants
  need end confirmation) is a dataset property. Plan: calibrate it on decoys — truncation decoys
  (trunc5/trunc3, one per expressed gene) added to the decoy annotation; `decoy_calibration.py`
  reports decoy pass rates per evidence class (positional-only, unique-read bins) and recommends
  min_unique / positional admissibility at α = 0.05. Interim run L1pos (min_unique 0, no end
  confirmation) queued for both datasets to measure the positional-admissible configuration.
- Negative control (L1classes: layer with the class-uniform measure, ONT λ8 g0): -id known recall
  0.331 (vs 0.868 with span-k), F1 0.492; novel-call precision 0.424 (containment rule works
  regardless of the measure). Attribution confirmed: the measure, not the LRT/family machinery.

## 2026-09-07 (13:00): ablations, Gate -1C, controls (all runs complete by 07:44)
- ONT ladder (λ8 g0, -id F1): class-uniform measure 0.492 → span 0.834 → span-k 0.873; no end
  confirmation: -rep novel-call precision 0.40 → 0.25; no discrete-evidence requirement: -id
  precision 0.907 → 0.838; both off: 0.824 (Bambu-like); EBIC: 0.869 (no gain). PacBio: -rep 0.942;
  without end confirmation novel recall 0.905 at F1 0.935; discrete requirement costless.
- Gate -1C with the layer (-rep, λ8 g0): targeted known recall 0.857 / 0.918 / 0.907 (StringTie3
  0.854 / 0.904 / 0.892), targeted novel 0.695 / 0.735 / 0.689 (0.387 / 0.386 / 0.368), F1 0.902 /
  0.920 / 0.915 (StringTie3 0.888 / 0.897 / 0.894; IsoQuant 0.871 / 0.900 / 0.894). Leads on every
  column; previously 6–10 points behind on targeted known recall.
- Truth sparsification (reads of 50% of expressed annotated isoforms removed): depleted isoforms
  reported — ONT: -id 0.084, -rep 0.189, StringTie3 0.112, Bambu 0.264; PacBio: 0.021 / 0.028 /
  0.093 / 0.090.
- Decoy over-annotation (skip, combo, trunc5, trunc3 per expressed gene): decoys reported — ONT: -id
  0.004, -rep 0.280, StringTie3 0.356, Bambu 0.361 (trunc5: 0.002 / 0.567 / 0.749 / 0.734); PacBio:
  0.003 / 0.018 / 0.040 / 0.037. Aggregate under over-annotation: ONT -id F1 0.732 (known-call
  precision 0.960) vs Bambu 0.665 (0.571), StringTie3 0.661; PacBio -rep 0.937 vs Bambu 0.916.
- Decoy calibration: positional-only decoy pass rate 0.42 (ONT), 0.26 (PacBio) → positional support
  is never a call on its own (uniform rule; the 98.7%-precise PacBio positional representatives are
  a property of this benchmark's permissive truth, not of the evidence). Target-decoy FDR of -id
  0.7% / 0.25% vs depleted-isoform rate 8.4% / 2.1%: real unexpressed siblings attract junction-error
  reads that random decoys do not; the depleted control is the operative null.
- Interval coverage (λ8 g0, no discrete requirement): PacBio 0.60, ONT 0.51 (anti-conservative,
  misspecified positional model); Spearman 0.84 / 0.81.
- Multi-agent analysis launched (workflow layer-evidence-analysis): anatomy of the 8.4% false
  depleted reports, evidence-rule trade-offs, PacBio contained-novel statistic.
- Sparsification re-evaluated against the remaining truth (depleted isoforms = false): ONT -id F1
  0.824 (P 0.836, known-call precision 0.895) vs Bambu 0.782 (0.719 / 0.735), StringTie3 0.770;
  PacBio -rep 0.920 (known-call precision 0.982) vs Bambu 0.860 (0.892), StringTie3 0.849.

## 2026-09-07 (14:00): evidence analysis (7-agent workflow; `reports/layer_evidence_analysis.md`) and L2 rule
- False identifications of read-depleted isoforms are not marginal calls (ONT median 6 unique reads,
  LRT 41 nats). Read tracing: 80% of their "unique" reads are junction-exact reads of expressed
  NOVEL isoforms that are not fitted candidates (51% not in the graph, 35% in the graph but never
  selected; only 32% of in-locus novel truths are in the ONT graph), 8% are sibling reads overrunning
  an exon boundary by 1–4 bp into a micro-segment, 7% junction errors. 68% of the false calls rest
  entirely on reads of a non-candidate transcript. PacBio inverts (15/24 junction errors, mostly
  ≤ 5 bp splice shifts landing on the depleted isoform's annotated site). No LRT/unique/fraction/EBIC
  threshold separates them at acceptable cost (min_unique 2: −24 false / −113 true on ONT; 4Δ: −37 /
  −98). Decision: keep `lrt > Δ ∧ n_unique ≥ 1` on both datasets; report the k-curve; present the ONT
  8.4% as a candidate-generation limit next to Bambu 26% / StringTie3 11%.
- Contained novel end-variants (PacBio): the decision set (594 excluded candidates whose chain is
  not otherwise called; 83 true / 511 false, all n_unique = 0) is separated by properties of the
  internal end: distance from the container's end (AUC 0.89; false median 65 bp = lost short first
  exon, true 265 bp), pile-up ratio (AUC 0.87), coincidence with a container splice site (491/510
  false within 10 bp). Rule G adopted (implemented 13:20, run L2): test only ends internal to the
  container; confirmed iff ratio > ratio* (calibrated q95, or a floor of 3 when the calibration is
  degenerate, > 20) ∧ ≥ 100 bp inside the container ∧ > 10 bp from any container splice site.
  Projected PacBio: +24 novel truths (0.875 → 0.890) at precision 0.621 → 0.625; dev panel confirms
  (0.857 → 0.864, F1 0.9424 → 0.9440). Risk flagged: the new conditions can also remove ONT
  confirmations (not measured by the projection) — checked by the ONT L2 run.
- Structural follow-ups (builder, "L3" ablation, not adopted yet): terminal-segment overlap rule
  (< 5 bp terminal coverage ignored unless at an annotated end), no admissible end within snap_tol
  of a splice site, ambiguity alternatives onto supported junctions within ±5 bp, clipped-exon test
  widened to ~10 bp; forced evaluation of in-graph novel paths above a read threshold in the layer.
- L2 containment semantics, two corrections found by the ONT rerun: (1) treating a novel end shared
  with the container as "not internal" re-admitted 32 positional-only end-variants on ONT (-rep
  novel-call precision 0.40 → 0.37, no recall gain); (2) contained candidates with no novel end of
  their own must also count as fragments. Final semantics: a contained candidate is a fragment when
  any of its novel ends is unconfirmed (shared ends by the pile-up test; internal ends additionally
  ≥ 100 bp inside the container and > 10 bp from its splice sites) or when it has no internal novel
  end. PacBio with the intermediate semantics: -rep F1 0.945, novel recall 0.883 (L1: 0.942 / 0.875).
- Operational: a `pkill -f`/`pgrep -f` pattern is defeated when the same command later mentions the
  script name literally (the Claude Code wrapper shell's command line matches and the session's own
  command is killed, exit 144). Kill by PID in a separate command; never launch and kill in one.
- L2 final (all-ends semantics), held-out: PacBio -rep F1 0.945 (known 0.967, novel 0.879 at 0.623);
  ONT -id 0.873 / -rep 0.868 (unchanged vs L1). L2 = final layer configuration. Queued: Gate -1C L2,
  controls under L2, S1 (search under span-k, λ ∈ {8,16,32,64}), L3a/L3b builder ablations
  (terminal-overlap 5 bp, end clusters ≥ 10 bp from splice sites [L3a only], clipped-exon overhang
  tolerance 10 bp) on the main and read-depleted BAMs.
- Gate -1C under L2 (-rep λ8 g0): F1 0.903 / 0.926 / 0.921 (nofl / trunc_deg / trunc_heavy),
  targeted known 0.857 / 0.918 / 0.907, targeted novel 0.705 / 0.739 / 0.692; StringTie3 0.888 /
  0.897 / 0.894 and 0.387 / 0.386 / 0.368 on novel targets.
- Controls under L2 (final): decoys reported -id 0.41% ONT / 0.29% PacBio (Bambu 36% / 3.7%);
  depleted isoforms 8.4% / 2.1% (Bambu 26% / 9.0%); F1 vs remaining truth ONT -id 0.824 vs Bambu
  0.782, PacBio -rep 0.924 vs 0.860. S1 (span-k search) and L3a/L3b (builder options) had died at
  launch (duplicated --noise-model flag; ISOBATH expanded in a shell without env.sh); relaunched
  18:30 as scripts/queue_S1_L3.sh. Gate 1 design workflow (3 designers, 2 judges) launched 18:20.

## 2026-09-07 (19:30): Gate 1 design chosen (`reports/gate1_solver_design.md`)
- 7-agent design panel (reader, three designers, two judges, synthesizer). Winner "PATHPRICE":
  exact linear pricing for L1 as coded — forward DP over (node, Aho-Corasick state over class
  chains, β = path-equals-trie-string, novel-junction count, exact prefix length L) carrying two
  accumulators (completed non-TSS-anchored classes scaled by e^{−L/σ5}, TSS-anchored ones) because
  the kernel numerators are log-additive per segment (−ℓ(s)/σ) and the normalisers z(T) depend only
  on the total, resolved at the sink; exact dominance at fixed (v, q, β): drop a state if another
  has L′ ≤ L, J′ ≤ J and both accumulators ≥ (every future coefficient is non-increasing in L,
  requires σ3 ≥ σ5, asserted). A designer's prototype matched brute-force argmax on 54/54 (27 real
  loci); measured states 3e3–2e5 (p50), 15k–80k (p90), ≤ 2.8e6 (p99), 6.5e6 (largest locus).
- Grafts: FW-step gain certificate on Φ_p(t) = Σ_c n_c log(1 + t(r_c − s_c)) with length-aware
  bounds inside total-length intervals + k-best + exact rescoring (the linear gap is inflated
  50–1000× by ε-explained classes and a chord bound was shown invalid); exact 1-D line-search gain as
  acceptance filter; k-best shortlists; Rmin/Rmax pruning; state budget with a 20-bp-binned bound
  fallback; concurrency semaphore. Outer loop: fully-corrective FW = existing em_fit +
  select_forced on the active set (annotated forced, price-and-repair rounds); the identification
  layer unchanged (over-cap loci gain novel candidates).
- Validation: proptest DP = enumerated max; 100 MIP problems (linear argmax = brute force at three
  θ; certificate ≥ brute-force max Φ); `--solver both` on all enumerable loci (F_colgen ≥ F_enum,
  identical-support fraction, MIP triage); inflated-locus and sub-DAG tests for the over-cap
  stratum (48% of ONT loci with ≥ 20 reads in v14); end-to-end tables as in the layer report.
  Kill criterion per plan: |A|/|P| > 1% on over-cap loci, or MIP agreement < 84/100 with a miss
  attributable to pricing. Work plan D1–D10 (trie, pricing DP, dominance/k-best, weights + colgen,
  local-search closure + CLI, certificate, Gate 1 runs, over-cap run, layer + tables, report).
- Implementation starts now (D1: chain trie).

## 2026-09-07 (23:20): S1/S2 (search under span-k) and L3a/L3b (builder options) — all runs complete
- Search under the span-k measure (v14 loci, class layer on top), held-out λ8 g0 -id/-rep vs the
  sweep: ONT -id F1 0.873 (L2) → 0.870 (λ128) / 0.890 (λ256) / 0.894 (λ512), novel recall 0.527 →
  0.715 / 0.658 / 0.564 at novel-call precision 0.418 → 0.399 / 0.543 / 0.638; λ512 -id beats Bambu
  (0.891) on ONT for the first time. PacBio -rep 0.945 (L2) → 0.953 (λ128) / 0.954 (λ256) / 0.950
  (λ512), novel recall 0.879 → 0.866 / 0.822 / 0.724 at precision 0.623 → 0.742 / 0.782 / 0.800; the
  search alone at λ256 reaches 0.954. The measure that made the layer work also makes the search
  find the truncated-read isoforms; the penalty must then be ~30–60× larger in BIC units (m = 256
  ≈ the per-read log-gain against a density background) — to be re-expressed per read in the paper.
- Builder options: L3a (terminal-overlap 5 bp + clipped-exon overhang tolerance 10 bp + no end
  clusters within 10 bp of splice sites) improves ONT (-id 0.881, depleted 7.6%) but costs PacBio
  11 points of novel recall (true novel isoforms starting at exon boundaries lose their admissible
  start) → the splice-site option is rejected. L3b (first two options only): ONT -id F1 0.884 (P
  0.916, novel recall 0.585 at 0.457, depleted 7.1%, sparsify F1 0.836); PacBio -rep 0.952 (P 0.948,
  novel recall 0.866 at 0.673, depleted 2.0%, sparsify 0.931). Adopted as builder defaults candidate.
- Launched C1 = L3b loci + span-k search (λ 128/256/512) + layer on both panels and on the L3b
  depleted-BAM loci (scripts/queue_C1.sh); λ to be chosen on the dev split.

## 2026-09-08 (07:30–12:15): C1 adopted as the default; Gate 1 pricing oracle built and validated
- **C1 = L3b builder options + span-k search + identification layer** is the new default
  (`build-loci --min-terminal-overlap 5 --clip-site-tol 10`; `solve-loci --noise-model span-k
  --lambda 128,256,512`). Held-out, λ256: ONT -id P 0.932 / R 0.859 / F1 0.894 (Bambu 0.891),
  known recall 0.876, novel recall 0.659 at novel-call precision 0.538; PacBio -rep 0.966 / 0.943 /
  **0.954** (Bambu 0.931), known 0.964, novel 0.812 at 0.781. λ chosen on the dev split (ONT dev -id
  0.884 at λ256 vs 0.892 at λ512; PacBio dev -rep 0.951 at λ256 vs 0.952 at λ128) and reported as a
  sweep; depth-stratified F1 picks λ256 in every PacBio stratum and in 2 of 4 ONT strata, so the
  BIC-form penalty is depth-stable and no λ ∝ N reparametrization is needed.
- Controls under C1: depleted isoforms reported 6.1% ONT (was 8.4% under L2) / 2.0% PacBio, vs Bambu
  26% / 9%; F1 against the remaining truth ONT -id 0.856 (L2 0.824, Bambu 0.782), PacBio -rep 0.929
  (L2 0.929, Bambu 0.860). Gate -1C (loci rebuilt): -rep λ128 F1 0.920 / 0.934 (nofl / trunc_deg),
  targeted known recall 0.873 / 0.923, targeted novel 0.574 / 0.665; trunc_heavy pending.
- **Gate 1.** Implemented `isobath-solve::trie` (Aho-Corasick over segment-id chains),
  `::pricing` (the exact linear oracle) and `::colgen` (column generation), plus
  `solve-loci --solver enumerate|colgen|auto` and `isobath check-pricing`.
  - Pricing DP: state (segment, automaton state, source-anchored flag, novel junctions, exact
    prefix length) with two accumulators; the positional kernels are log-additive per segment and
    the normalisers depend only on the total length, resolved at the sink. Dominance (shorter
    prefix, both accumulators larger) is exact because every remaining factor is non-increasing in
    the prefix length; it requires σ3 ≥ σ5, which both datasets satisfy.
  - Validation: 900/900 exact value matches against exhaustive enumeration on real loci (150 loci ×
    3 weight vectors per dataset), 894/900 identical argmax (the six are ties). Median 77 µs
    (PacBio) / 702 µs (ONT) per pricing call; states/paths ≤ 0.4 (PacBio) / 1.5 (ONT small loci).
  - Over-cap loci (the 38–48% the enumerator cannot touch): 519 ONT loci with up to 1.3e18 paths
    solved; columns/paths ≤ 0.0012, max 11.6M DP states, median 6 ms, no truncation. Far inside the
    Gate 1 kill criterion (materializing > 1% of paths).
  - Column generation vs enumeration on enumerable loci (λ256, g0): objective ≥ enumerated on 89.8%
    of loci (1.5% strictly better), identical support 78%; among the 10% below, median deficit 61
    nats against objectives of 1e4–1e5. Cause diagnosed: the unpenalized optimum is degenerate, and
    the penalized support is not always reachable by single-column steps from the annotated seed —
    38 of the 60 worst loci genuinely lack a column, the rest are local-search artifacts. Coverage
    and residual pricing directions, leave-one-out (swap) pricing and a wider dense start were added
    (each helped ≤ 1 point); a second generation run from an empty seed adds 1.2 points at 2.6× cost
    and is available as `--colgen-multistart` but off by default. The shipping mode is `auto`, where
    enumerable loci are unaffected and column generation only *adds* candidates above the cap; the
    end-to-end effect of that is the run now queued (G1).

## 2026-09-08 (14:50): Gate 1 end-to-end — whole transcriptome and the over-cap stratum
- **Whole transcriptome** (no locus panel; 45,546 multi-exon truth, 39,330 known / 6,216 novel).
  PacBio: colgen -rep P 0.989 / R 0.940 / **F1 0.964** (novel recall 0.801 at novel-call precision
  0.935) vs enumerate-only 0.959, Bambu 0.941, IsoQuant 0.941, StringTie3 0.932, LRAA 0.886. ONT:
  enumerate -id/-rep 0.843 (novel recall 0.116), colgen -rep 0.822 with novel recall 0.302 at 0.297;
  Bambu 0.847, StringTie3 0.813. So on PacBio the implicit solver is worth 2.3 F1 points over the
  best tool genome-wide; on ONT it converts precision into novel recall and ties Bambu.
- **Over-cap stratum** (loci the enumerator cannot touch: 7,297 ONT / 361 PacBio loci with ≥ 20
  reads; previously annotated-only). Penalty sweep, λ chosen on the dev split, held-out reported:
  - PacBio: λ256 F1 0.937 (annotated-only 0.895, Bambu 0.911), novel recall 0.846 at precision
    0.728 where annotated-only recovers none. Dev agrees (0.953 vs 0.875 vs 0.898).
  - ONT: λ256 0.790 → λ1024 0.830 → λ2048 0.832 vs annotated-only 0.825 and Bambu 0.843; at λ2048
    novel recall 0.098 at precision 0.596 (Bambu 0.053 at 0.413), at λ1024 0.158 at 0.456. Dev
    picks λ2048 (0.835) with λ1024 and annotated-only within 0.4 points. Operating point above the
    cap: λ256 on PacBio, λ2048 on ONT — strictly better than annotated-only on both aggregate F1 and
    novel discovery, chosen by the same dev-split procedure as the main λ.
  - Reading: the ONT over-cap loci are those whose path space is inflated by alignment noise, and
    novel-call precision there is low for every method (StringTie3 0.196 on the same stratum). The
    solver is not the limitation; the graph is.
- Gate 1 kill criteria: not triggered. Column generation materialises ≤ 0.12% of the path space on
  over-cap loci, the pricing oracle is exact against enumeration (900/900), and where both solvers
  apply the objective matches or beats the enumerated one on 90% of loci (median deficit 61 nats
  against objectives of 1e4–1e5, cause diagnosed and documented).
- Process notes for the write-up: (a) the first auto-mode comparison looked like a regression only
  because including the over-cap loci enlarges the evaluation panel — strata must be compared
  separately; (b) four rounds of tuning column generation by hypothesis cost more than the single
  measurement (which loci actually lack a column) that settled it.

## 2026-09-08 (19:45): final configuration, end to end
- Whole transcriptome (final run FIN): PacBio -rep P 0.989 / R 0.940 / F1 **0.964** (Bambu 0.941,
  IsoQuant 0.941, StringTie3 0.932), novel recall 0.801 at novel-call precision 0.935 (Bambu 0.518 /
  0.842); ONT -rep 0.847, tied with Bambu (0.847), novel recall 0.192 at 0.559 vs Bambu 0.084 at
  0.262. The over-cap penalty scale moves ONT from 0.822 to 0.847.
- Held-out panel, every method on the same panel (which now includes the over-cap loci): PacBio ours
  0.953 vs Bambu 0.929 / IsoQuant 0.925 / StringTie3 0.919; ONT Bambu 0.858 vs ours 0.849 vs
  StringTie3 0.820, with our novel recall 0.204 at 0.558 against Bambu's 0.088 at 0.466.
- Gate -1C under the final configuration: F1 0.918 / 0.932 / 0.926, targeted known 0.865 / 0.915 /
  0.904, targeted novel 0.582 / 0.665 / 0.605 (StringTie3 0.888 / 0.897 / 0.894 and 0.387 / 0.386 /
  0.368). Sparsification: depleted isoforms reported 11.2% ONT / 2.0% PacBio at the identified tier
  vs Bambu 34.8% / 8.9% and StringTie3 18.2% / 9.3% (larger panel than the earlier run, so the rates
  are not comparable with the 6.1% / 2.0% recorded on 2026-09-08 morning).
- Standing methodological check added to the reports: enabling column generation changes which loci
  are evaluable (over-cap loci stop being skipped and enter the panel), so every cross-configuration
  comparison must fix the panel first and report the enumerable and over-cap strata separately. This
  artifact produced two apparent regressions before it was identified.

## 2026-09-08 (20:30): quantification evaluated for the first time; ONT in-catalog diagnosis
- `python/eval_quant.py` compares every quantifying method against the simulator's per-read truth in
  two views (matched = where the method commits; expressed = all expressed truth with zeros for
  misses). Report: `reports/quantification.md`.
  - PacBio: ours matched Spearman 0.973, MARD 0.050, median |log2FC| 0.026, 96% within two-fold —
    the most accurate of any method by absolute error (Bambu 0.967 / 0.060 / 0.055; IsoQuant has the
    best rank correlation, 0.982, but a 1.31-fold systematic scale error and 4,772 fewer
    transcripts). Joint view: ours Spearman 0.871 vs LRAA 0.742, Bambu 0.712, StringTie3 0.694,
    IsoQuant 0.447.
  - ONT: ours matched 0.791 vs Bambu 0.807 (MARD 0.298 vs 0.289), joint 0.427 vs StringTie3 0.465
    and Bambu 0.395. No method quantifies ONT well.
- ONT in-catalog gap, composition (FIN panel, 11,762 known truth, identified-tier recall 0.852): of
  1,694 missed candidates, the n_unique distribution is 0 at every decile — the entire residual is
  the shared-evidence stratum, transcripts with no read that is theirs alone. Among the 5,278
  zero-unique annotated candidates 31% are expressed, so committing them all would add ~1,640 true
  and ~3,640 false calls; that is the same precision/recall curve Bambu sits on with count>0, and
  our -fam tier already occupies the high-recall end (known recall 0.934 vs Bambu 0.938).
- Consequence: the remaining ONT in-catalog accuracy is not reachable by decision rules on the
  current evidence; it needs more information out of the reads. Two concrete modelling items, both
  specified in the original design and never implemented, both expected to help identification and
  quantification together: (a) a nonparametric truncation kernel (the exponential is misspecified —
  interval coverage 0.51, free-ε 0.86 under a chain-free positional measure), (b) a junction-error
  component for the 18% of ONT reads carrying a junction their source lacks.

## 2026-09-08 (22:45): nonparametric truncation kernel — implemented, measured, NEGATIVE
- Implemented `TruncKernel` (32 fixed bins, piecewise-uniform density, at-risk correction for
  transcripts too short to exhibit a distance), estimated from the same single-isoform loci as the
  rest of the end model, behind `--trunc-kernel exp|hist`. The estimated shape differs from the
  fitted exponential exactly as predicted: on ONT the exponential puts 1.6% of its 5' mass in
  [0,20) bp and decays, the empirical distribution puts 0.001% there and peaks near 2 kb.
- Result: **the shape was wrong but it does not matter.** Held-out, λ256, hist vs exp:
  - ONT: F1 0.848 vs 0.849 (-rep); known recall 0.908 vs 0.902 (+0.6 pts), and 0.946 vs 0.934 at
    the family tier (+1.2 pts) — the targeted stratum did improve — but novel recall fell 0.204 →
    0.167 and novel-call precision 0.558 → 0.494, netting to zero.
  - PacBio: every metric within noise (F1 0.952 vs 0.953, abundance identical, coverage 0.71 vs
    0.72), as expected where 97% of transcripts have a full-length read.
  - Abundance (ONT, matched): Spearman 0.797 vs 0.791, MARD 0.295 vs 0.298, within-two-fold 0.659
    vs 0.651. Interval coverage 0.430 vs 0.420. All improvements are real in sign and negligible in
    size.
- Reading: correcting the *shape* of the truncation distance distribution recovers almost nothing
  because the distribution is nearly flat over the range that matters, so it carries little
  information about *where a read came from* either way. The 51% interval coverage is therefore not
  caused by the exponential's shape; it is the variance of the truncation process itself. The ONT
  shared-evidence stratum stays unresolved: positional evidence is weak on this data for a reason
  the kernel cannot fix.
- Decision: keep the implementation (it is the right model and it makes the family tier 1.2 points
  better on known recall), default stays `exp` so the pricing DP's log-additivity and the frozen
  comparisons are untouched; `hist` documented as an option with its measured effect. The remaining
  ONT lever is the junction-error component, which attacks a different quantity (18% of reads with a
  junction their source lacks) rather than the positional model.

## 2026-09-09 (00:30): how much of the remaining ONT gap is recoverable — claim corrected
- I had claimed the ONT transcripts we miss are unrecoverable by any method because they have no
  read that is theirs alone. The test built to support that claim refuted it. Training a gradient
  boosting classifier on observable features only (locus-grouped 5-fold CV, truth labels, so an
  upper bound on any real method) over annotated candidates in the held-out panel:
  - zero-unique stratum (n = 5,278, 31.1% expressed): AUC 0.795 overall, 0.775 evidence-only
    features, 0.704 annotation-only, 0.473 prevalence-only.
  - The decisive question was whether that is locus-level prior or within-locus discrimination.
    Within-locus pairwise AUC (4,512 expressed/unexpressed pairs inside the same locus, where any
    locus-level covariate scores 0.5 by construction): compatible-read share **0.784**, transcript
    length 0.724, gradient boosting 0.730, fitted abundance 0.578, our removal LRT 0.555, unique
    reads 0.500. So the evidence *does* discriminate between co-compatible siblings, and our LRT is
    much weaker than the raw compatible-read share for that decision.
- Size of the opportunity, measured: adding zero-unique candidates above a compatible-read-share
  threshold to the identified tier gives (precision / known recall) 0.895 / 0.933 at share ≥ 0.5,
  0.855 / 0.956 at ≥ 0.3, against the current representative tier at 0.900 / 0.908 and family tier
  at 0.862 / 0.941. The added calls are at best 52% precise. So the information is real but the
  achievable operating points sit on essentially the curve the tiered reporting already traces.
- Conclusion for the paper: state what is measured — the evidence carries within-locus information
  about co-compatible isoforms (AUC 0.78), our likelihood-ratio statistic captures little of it
  (0.56), and the tiers already reach the operating points that information supports. Do not claim
  unrecoverability.

## 2026-09-09 (01:00): junction-error model — implemented, measured, NEUTRAL
- Implemented: every read carrying an unannotated junction also carries the chain it would have had
  if the aligner had read through, weighted by a junction-error rate (`build-loci --junction-error`,
  `ReadClass::err_alts` with a separate weight from the ambiguity alternatives). At rate 0.08 it
  applies to 28% of ONT read classes.
- The model is clearly better at explaining the data: the fitted background weight halves, from
  ε = 0.080 to 0.033, i.e. more than half the previously unexplained reads are now attributed to
  transcripts rather than to a structureless artefact component.
- It changes no decision. ONT held-out, λ256: -rep F1 0.848 vs 0.849, known recall 0.904 vs 0.902,
  novel recall 0.185 vs 0.204 at novel-call precision 0.565 vs 0.558; -id 0.845 vs 0.846. Abundance
  is unchanged to within noise (matched Spearman 0.788 vs 0.791, MARD 0.301 vs 0.298).
- Taken with the truncation-kernel result, both read-model refinements aimed at the ONT gap are
  neutral, and the identifiability measurement says why: the binding constraint is not the read
  model but the decision statistic. The removal likelihood ratio asks what a transcript adds given
  its siblings, which is zero by construction when the siblings explain its reads, while the share
  of locus read mass consistent with a transcript ranks siblings correctly 78% of the time. Default
  stays off for both; the next change worth making is to the statistic, not the likelihood.

## 2026-09-09 (02:00): read-share identification route — implemented and calibrated on the control
- Rule: an annotated candidate with no read of its own (which the removal LRT cannot identify, since
  its siblings explain its reads by construction) is reported at the representative tier when the
  share of the locus's read mass consistent with it reaches τ. Evidence label "read share"; the
  identified tier is untouched.
- Calibration uses the read-depletion control, not the truth of the analysed data
  (`python/calibrate_share.py`): τ is the smallest threshold whose pass rate among transcripts whose
  reads were all removed is ≤ 20%. ONT τ = 0.78 (null 0.180, recovers 0.344 of the expressed
  zero-unique candidates); PacBio τ = 0.20 (null 0.190, recovers 0.225). The control is conservative:
  removing reads shrinks locus totals and inflates every remaining candidate's share, so the same
  nominal rate admits fewer transcripts on undepleted data (truth-based estimate of the added calls'
  precision 0.52, control-based 0.39; measured on the real panel, 0.509).
- Effect, held-out, λ256: ONT -rep F1 0.851 vs 0.849, known recall 0.914 vs 0.902 (+1.2 pts) at
  precision 0.879 vs 0.888 (−0.9); 322 candidates entered by this route, 50.9% expressed. PacBio
  unchanged (0.952 vs 0.953; 22 candidates, 22.7% expressed) — as expected, the stratum is small
  there. The identified tier is bit-identical in both.
- Reading: the route converts the measured within-locus information (AUC 0.784 for read share) into
  about a point of known recall, roughly the size the earlier ceiling analysis predicted. It is a
  reporting tier with a stated, control-derived false-report rate, not an identification claim.

## 2026-09-09 (07:45): bootstrap confidence intervals over loci
- `python/bootstrap_ci.py` resamples loci (the independent unit: transcripts within a locus compete
  for the same reads) and recomputes precision/recall/F1 per method; `eval_gtf.py --per-pred` now
  writes the per-prediction table it needs. 2,000 resamples, genome-wide, final configuration.
- PacBio (4,629 units): ours F1 0.9633 [0.9615, 0.9651]; Bambu 0.9411; IsoQuant 0.9405; StringTie3
  0.9319; LRAA 0.8863. ΔF1 vs Bambu +0.0222 [0.0200, 0.0246] — significant. Bambu vs IsoQuant is
  *not* separable (−0.0005 [−0.0024, 0.0013]), so the honest statement is that we lead a tied pair.
- ONT (4,849 units): ours 0.8471 [0.8432, 0.8509]; Bambu 0.8466; ΔF1 +0.0005 [−0.0023, 0.0033] —
  a statistical tie on aggregate. StringTie3 −0.0334, LRAA −0.1446, IsoQuant −0.1722, all
  significant. The ONT claim is therefore "indistinguishable from the best tool on aggregate, with
  2.3× its novel recall at twice the precision", not a lead.
- Paper updated with the intervals.

## 2026-09-09 (13:50): SIRV spike-ins — first real-data result
- Setup: LRGASP WTC11 reads (10.9M ONT, 7.4M PacBio primary alignments) aligned to GRCh38 plus the
  seven SIRV sequences, so human reads compete for the spike-in alignments; 118,798 ONT and 48,928
  PacBio alignments land on SIRV. Truth = the 69 SIRV isoforms. Three annotation regimes: complete,
  insufficient (28 of 69 withheld), over-annotated (28 decoys added by our generator).
- **Discovery, both platforms, is confirmed on real data.** Insufficient annotation, recovery of the
  withheld isoforms: PacBio ours 0.84 vs StringTie3 0.52, Bambu 0.00; ONT ours 0.76 vs 0.32, 0.00.
  Aggregate F1 in that regime: PacBio 0.933 vs 0.850 / 0.729; ONT 0.718 vs 0.752 / 0.742.
  Over-annotation, decoys reported: PacBio ours 0/28 vs StringTie3 16/28, Bambu 7/28; ONT ours
  1–4/28 vs 21/28, 16/28.
- **A real ONT precision problem the simulation understated.** With the complete annotation, where
  every novel call is false by construction, we make 43 novel calls on ONT (F1 0.71 vs Bambu 1.00,
  StringTie3 0.93) against 13 on PacBio (F1 0.97 vs 0.99). 32 of the 43 carry a novel junction with
  a median of 125 unique reads and LRT 2182 — systematic misalignment at ~17k reads per gene, not
  marginal noise.
- Diagnosis: a canonical-motif filter would not fix it. 140 of 161 novel junctions in the ONT SIRV
  graphs are canonical (GT-AG and friends): the aligner is snapping to real dinucleotides. Raising
  the relative junction-support threshold does help — false novel calls fall 43 → 34 → 28 → 23 as
  `--min-junction-frac` goes 0.002 → 0.01 → 0.02 → 0.05, with known calls unchanged at 57 throughout.
  The cost of that on genuine novel isoforms is being measured on the LRGASP simulation, where novel
  truth exists; the SIRV data cannot measure it because all 69 isoforms are annotated.
- IsoQuant failed in all six SIRV regimes (its gene database build on the SIRV GTF); to be diagnosed.

## 2026-09-09 (13:10): a false-discovery knob for novel calls — mechanism, and what the calibration can and cannot do
- Bambu's NDR (`calculateNDROnTranscripts`, `calculateNDR` in bambu-extendAnnotations-utilityExtend.R):
  candidates are scored by a pretrained classifier, labelled TRUE iff their structure equals an
  annotated transcript, sorted by score, and NDR at rank k is the running fraction of non-matching
  candidates, monotonised. The null class is therefore *the novel transcripts themselves*, which is
  why Bambu recovered 0 of 25 withheld SIRV isoforms on both platforms while we recovered 21 and 19.
- Ranking is feasible for us: over novel calls on the ONT panel (2,270 calls, 57.9% correct), the
  best single statistic is the likelihood ratio relative to the selection threshold, AUC 0.690
  (n_unique 0.635, n_compatible 0.600, θ 0.657). Thresholding gives a usable curve: target 0.3 keeps
  1,100 calls at a realised rate of 0.299. On PacBio the knob is nearly moot (baseline rate 0.058).
- Proposed improvement over Bambu: withhold a random fraction of the annotation, and use the
  transcripts recovered from the withheld set as the *true* component — the class Bambu cannot
  estimate. **The exchangeability check failed.** Holdout run on ONT (22,366 of 111,832 transcripts
  withheld): withheld annotated transcripts are recovered at 0.047 against 0.189 for genuinely novel
  isoforms. Stratifying by structural class does not explain it (0.049 vs 0.163 for novel
  combinations, 0.045 vs 0.191 for novel junctions). Read support does: median 70 reads for withheld
  annotated against 765 for novel isoforms, and within a support bin the rates converge to within a
  factor of ~1.5 (100–499 reads: 0.076 vs 0.147; 500+: 0.145 vs 0.217).
- Consequence for the design: the holdout class is usable only conditional on read support, and even
  then it underestimates recoverability by roughly 1.5×, so any FDR derived from it is conservative
  rather than calibrated. That is worth shipping as a bound, stated as such — it is still strictly
  better founded than a null that labels real novel transcripts as false — but it is not the
  well-calibrated estimator I described before running the check.

## 2026-09-09 (13:30): how the novel-call knob should enter the validation, and its default
- Effect on the headline metric, held-out panels, sweeping the novel-call score from keep-all to
  keep-8%: ONT aggregate F1 0.8584 → 0.8476 (max 0.8587 at keep-75%), essentially flat; PacBio
  0.9913 → 0.9135, strictly decreasing, because PacBio novel calls are already 95.6% precise.
  Novel-call precision meanwhile rises 0.682 → 0.962 (ONT) and 0.956 → 0.982 (PacBio).
- **Default: knob off (no novel-call filtering).** Tightening cannot help PacBio and does not help
  ONT aggregate, so a tightened default would trade a real PacBio loss for nothing. Exposing it as
  `--novel-score-min` with the documented curve serves users who want higher-precision novel calls.
  Tuning this default on the reported metric would also compound the one parameter we already choose
  on a development split (λ); one tuned knob is disclosable, two starts to look like fitting.
- **Validation: report curves, not points, and add a volume-matched comparison.** Every method has
  such a knob (Bambu NDR, StringTie3 -c/-f, IsoQuant counts, LRAA isoform fraction), so the fair
  presentation is a precision-recall curve per method swept over its own parameter. The sharpest
  single number is precision at matched novel-call volume, which removes the "it simply calls more"
  objection entirely: at Bambu's own novel-call count our novel-call precision is 0.789 against
  0.466 on ONT and 0.984 against 0.692 on PacBio.
- Caveat on my own quick sweep: the recall column in that scratch computation counted matching
  predictions rather than distinct truth transcripts, so it exceeds 1 on PacBio where several
  predictions match one novel transcript. The precision figures are unaffected; recall for the paper
  must come from the distinct-truth evaluation.

## 2026-09-09 — Bambu's zero novel calls on SIRV are a calibration artifact, and a novel-abundance floor is free

**Why Bambu reports nothing novel on SIRV.** Its NDR threshold comes from `recommendNDR`, which fits a
cubic regression of novel-discovery rate on model score and needs at least 50 read classes both
matching and not matching the reference (`calculateNDROnTranscripts`,
`env/src/bambu/R/bambu-extendAnnotations-utilityExtend.R:180`). SIRV has seven genes, so the fit is out
of domain: Bambu falls back to `NDR = 1 - model score` and recommends 0 in the complete and
over-annotated regimes and 0.172/0.213 in the insufficient one, at which nothing passes. Every SIRV run
logs `WARNING - Less than 50 TRUE or FALSE read classes for NDR precision stabilization`. Its zero in
the complete regime and its zero recovery in the insufficient regime are therefore the same artifact,
not discrimination. We were running Bambu correctly, at its defaults; the defaults do not calibrate on
a seven-gene reference.

Swept explicitly (`scripts/sirv_bambu_ndr.sh`, evaluated by `python/sirv_ndr_curve.py`), Bambu does
discover: on PacBio insufficient it makes 0/2/3/8/13/13 novel calls at NDR 0.1/0.3/0.5/0.7/0.9/1.0.
All SIRV comparisons against Bambu must use this sweep rather than its default operating point.

**Novel relative-abundance floor.** The false novel calls in the SIRV complete regime sit at low share
of their locus (ONT median theta 0.015 against 0.118 for annotated calls), while genuine discoveries do
not. A floor applied to unannotated candidates only, `--novel-min-theta` (default 0.01), is free on
every measurement we have: SIRV ONT complete false novel calls drop 43 to 32 with withheld recovery
unchanged at 19/25 and annotated reporting unchanged at 57; PacBio is unchanged in both regimes; on the
LRGASP ONT genome-wide predictions the same rule retains 1313 of 1314 correct novel calls and raises
novel-call precision from 0.579 to 0.597.

Raising the floor further trades recall for precision on real data at a rate the simulation badly
understates. On SIRV ONT, theta >= 0.05 removes 30 of 43 false calls but drops withheld recovery from
19/25 to 11/25, whereas on LRGASP the same threshold appeared to cost only 1.7% of discoveries. The
knob is therefore exposed but not raised by default, and the simulation alone is not sufficient to
choose its value.

**Genome-wide confirmation of the floor (ONT, layer_SH base, same loci and configuration, only
`--novel-min-theta 0.01` added).** Predictions fall from 42,786 to 42,719; every removed call is a
false novel call. True positives, recall, and all three support strata are identical to the digit.

| set | precision | recall | F1 | novel calls | novel precision | novel recall |
|---|---|---|---|---|---|---|
| representatives, no floor | 0.8772 | 0.8191 | 0.8471 | 2135 | 0.5593 | 0.1916 |
| representatives, floor 0.01 | 0.8785 | 0.8191 | 0.8478 | 2068 | 0.5774 | 0.1916 |
| identified, no floor | 0.9422 | 0.7685 | 0.8465 | 2105 | 0.5658 | 0.1914 |
| identified, floor 0.01 | 0.9439 | 0.7685 | 0.8472 | 2036 | 0.5850 | 0.1914 |

The post-hoc estimate is confirmed: the floor is free at its default, buying about 1.8 points of
novel-call precision for no measurable recall cost.

**Clean A/B on the reported configuration (layer_FIN, both platforms, only the floor added).**

| platform | set | novel precision | novel recall | F1 |
|---|---|---|---|---|
| ONT | no floor | 0.5593 | 0.1916 | 0.8468 |
| ONT | floor 0.01 | 0.5774 | 0.1916 | 0.8474 |
| PacBio | no floor | 0.9351 | 0.8012 | 0.9643 |
| PacBio | floor 0.01 | 0.9377 | 0.8004 | 0.9644 |

Free on ONT. On PacBio it is not literally free: it costs five of 6,216 novel isoforms (0.0008 of
novel recall) for 0.0026 of novel precision, a net F1 gain of 0.0001. Paper table and text updated.

## 2026-09-09 — Real WTC11 whole transcriptome: end model confirmed, novel-junction reproducibility is a negative result

First genome-wide evaluation on real reads (7.2M PacBio, 9.0M Nanopore, one sample, GENCODE v38 basic,
identical alignments for all methods). No truth, so corroboration is by evidence not used to call:
cross-platform replication, CAGE peaks, PolyASite clusters. Full numbers in `reports/wtc11_real.md`.

**Confirmed.** End support holds on real data. Our novel calls lose only 8 points of both-ends support
relative to our own annotated calls on PacBio, the smallest gap of any method except IsoQuant, and we
lead on PacBio 3' end support outright.

**Negative.** Our novel junctions reproduce across platforms less often than every baseline's: 0.138
against Bambu 0.222, StringTie3 0.251, IsoQuant 0.176. Bambu finds more reproducing novel junctions in
absolute terms (295 to our 259) while calling fewer on both platforms. Depth-matching makes it worse,
not better (ours 0.155, Bambu 0.254). No over-cap loci on this data, so the platform-dependent penalty
scale is not the cause. Our novel junctions are also the least canonical (95.2% against Bambu's 99.5%),
but that explains under a tenth of the gap — 1,532 non-reproducing novel junctions are canonical.

The metric conflates precision with cross-platform recall and should not be read as a pure precision
measure. It is still the third independent line of evidence pointing at novel-call quality on the
discovery side, after the SIRV complete-regime false calls and the simulation's novel precision.

**Also measured.** Fitted background weight is 0.219 (real PacBio) and 0.147 (real Nanopore) against
0.033 on the simulation. Real data carries four to seven times the artefact mass the simulator
generates, which bears on how much any simulation-only number should be trusted.

**Correction and follow-up on the novel-junction finding (same day).** The first read-level diagnostic
keyed junctions on the read's alignment strand. For cDNA that is not the splice strand, which
minimap2 reports in the `ts` tag. Redone strand-free, junction identity being (chromosome, donor,
acceptor):

| method | PacBio novel junctions | corroborated by ONT reads |
|---|---|---|
| bambu | 1,329 | 0.528 |
| ours | 1,878 | 0.479 |
| stringtie3 | 7,013 | 0.405 |
| isoquant | 17,112 | 0.282 |

On the measure that isolates false calls from cross-platform recall we are second, not last, and 4.8
points behind Bambu rather than 8.4. The call-level statistic overstated the deficit by charging us
for junctions we can see and fail to report.

Three candidate causes tested, all ruled out: the novel-junction penalty (quartering it moves the ONT
count 1,257 to 1,259), the junction-error model (off by default, never ran), and the depth-relative
junction threshold (dropping 0.002 to 0 recovers 1 of 641 targets while cutting the ONT novel-junction
count to 1,091 and lowering reproducibility and end support). Of the 641 ONT-supported junctions we do
not call, 450 have both boundaries in the ONT graph but only 210 survive as an edge, and none of those
210 is selected at any tier. The remaining cause is not identified; do not guess at it.

## 2026-09-09 — Runtime benchmark and graph-construction speedup

All methods on one BAM, one annotation, 16 threads, alignment excluded (shared). Full table in
`reports/benchmark.md`. We are second fastest on both platforms: PacBio 164 s against StringTie3's
97 s, Bambu 672 s, IsoQuant 905 s; Nanopore 176 s against 99 s, 589 s, 954 s. Peak memory 5.1-5.5 GB,
above StringTie3 (0.6 GB) and IsoQuant (2.2-3.0 GB), below Bambu (7.8-11.5 GB). No optimization
emergency; the certificate is the better use of time.

Profiling graph construction showed 35 of its 40 s on PacBio was single-threaded BAM reading.
`read_bam_with_threads` now uses `bgzf::io::MultithreadedReader`. Graph construction: PacBio 40 s to
25 s, Nanopore 67 s to 26 s, output byte-identical on both (`loci.jsonl` and `loci.stats.tsv`
compared with `cmp`). The residual 20 s is record parsing at ~2.7 µs/record. Peak memory is unchanged
because it is set by holding all reads in memory, which would need streaming to fix.

## 2026-09-09 — Optimality certificate: valid, implemented, and too loose to use

`certify()` in `crates/isobath-solve/src/colgen.rs`, validated by `isobath check-certificate`.

The construction: admitting path `p` at weight `γ` changes the log-likelihood by
`Σ_c n_c log(1 + γ u_c)`, `u_c = (1−ε)(L_cp − S_c)/y_c`. Dropping the classes `p` explains worse and
taking `γ=1` bounds the gain by a sum of concave increasing functions of the per-class likelihoods.
Each concave function lies under any of its tangents, so for tangent points `L0_c` the affine
majorant `a_c + b_c L` with `b_c = φ'_c(L0_c)` gives

    max_p [gain(p) − λ_J J_p] ≤ Σ_c a_c + max_p [Σ_c b_c L_cp − λ_J J_p]

whose right-hand side is one pricing call plus a constant. Since the dynamic program has no place for
a per-class constant, negative intercepts fold into the slope via `a_c ≤ (a_c/l_max) L`. Several
tangent points are tried and the smallest bound kept.

**Validated: 300 of 300 checks on enumerable PacBio loci confirmed the bound is a genuine upper bound
on the exact best gain over every path outside the active set.** The theorem is right.

**But it certifies 0 of 300.** With λ0 ≈ 3.44 nats, the bound's median is 862 nats on loci where the
true best gain is exactly 0 — about 250× too loose. The looseness is not the tangent choice and not
`l_max`: it is inherent to the linear relaxation, which lets a single hypothetical path collect the
best available term from every read class at once, when no real path can. Folding the negative
intercept into the slope moved the median only from 922 to 862.

A useful certificate needs something stronger than a first-order relaxation. Do not report this as a
contribution in its current form.

## 2026-09-10 — Graph construction: streaming rewrite, and mimalloc rejected

**Streaming coordinate sweep.** `build-loci` held every alignment of the library in memory, so peak
memory grew with sequencing depth. The BAM is coordinate-sorted and loci on one strand are disjoint,
so a locus can be built and its reads released as soon as the sweep passes its end. `for_each_read`
in `isobath-reads` streams alignments; `build_loci` assigns each to its best-overlapping open locus
and retires loci behind the cursor in batches of 256.

| | before | after |
|---|---|---|
| PacBio peak memory | 4.67 GB | 0.28 GB |
| Nanopore peak memory | 5.64 GB | 0.66 GB |
| PacBio wall | 22.4 s | 24.4 s |
| Nanopore wall | 26.2 s | 26.1 s |

A 16× and 8.6× memory reduction; at most 5 (PacBio) and 10 (Nanopore) loci are open at once, so peak
now tracks locus depth rather than library depth. **Output is identical**: `loci.jsonl` and
`loci.stats.tsv` compare equal to the batch implementation on both platforms after sorting (order
differs because loci are now emitted in coordinate order).

One real bug was caught by that comparison and is worth remembering: `Iterator::max_by_key` returns
the *last* maximum on ties, while a hand-written `if ov > best` scan keeps the first. Six loci in
repeat regions changed hands before the scan was switched to `>=`. Any rewrite of a `max_by_key` must
preserve its tie-breaking.

**mimalloc: rejected.** Two replicates per allocator, alternating, on the full PacBio workload.

| stage | system | mimalloc |
|---|---|---|
| solve wall | 137.3 / 123.6 s | 162.0 / 160.3 s |
| solve CPU | 1319 / 1317 s | 1306 / 1300 s |
| build wall | 22.4 / 22.8 s | 20.0 / 20.0 s |

mimalloc is 11% faster on graph construction and 23% *slower* on solving. CPU time is unchanged, so
the loss is parallel efficiency: 63% of 16 threads with the system allocator against 51% with
mimalloc, alongside higher resident memory (2.45 GB against 2.10 GB). Since solving dominates,
mimalloc costs 18% end to end and the dependency was removed. Do not re-adopt it globally without
re-measuring the solver.

## 2026-09-10 — Solver optimization: 1.57× wall, 38% less CPU

Profiling (`cache/perf`, frame pointers forced on; `--call-graph fp`, never `dwarf`) put 68% of solver
cycles in EM fitting, 61% in `em_fit_fixed` alone, and only 11% in the pricing DP including its sort.
The support search (`select_forced`) accounts for 68.5% of cycles with children.

**1. EM restricted to the active paths (exact).** `em_fit_fixed` scanned every column of the likelihood
matrix although only the current support can hold weight; every other path contributes exactly 0.0 to
each row sum. The fit now compacts to support ∪ fixed once per call, which also shrinks the
per-iteration accumulator and lets the final log-likelihood reuse the compact rows instead of a
separate full scan. CPU 1318 s → 785 s (−40%), **bit-identical**.

A subtlety worth remembering: the first version summed the two normalizing sums in sorted path order
rather than the caller's `support` order. Floating-point addition is not associative, and that alone
moved one transcript of 97,549 in and out of the selected support. The order is now pinned with a
comment. Insisting on bit-identity rather than "close enough" is what caught it.

**2. Dominance prune sort (one benign tie changed).** For the worst locus, >50% of cycles were in the
sort inside `pricing::prune`, which compared states through an index indirection — two random reads
into an arena of 16.4 M entries per comparison. Decorating with the sort key first makes comparisons
contiguous: that locus went 103.6 s → 67.1 s. The state index is now the final sort key, so the
surviving set no longer depends on the sort's tie handling. This changes one tie: one novel transcript
at L1288 becomes a different, equally-scoring path (identical LRT 32.343) and one locus generates 397
columns instead of 398. Not bit-identical, and it was wrong to call it so after checking one locus in
isolation.

**3. Scheduling: only the worst few loci moved to the front.** Cost per locus spans orders of
magnitude; the worst single locus of the human transcriptome (L14996_chr15_+_24101826_25182051, 1.08 Mb,
111 annotated transcripts, 2.6e37 paths, 16.4 M DP states) took 104.7 s where the next took 5.8 s, so it
alone set the wall clock. **Sorting every locus by cost is reproducibly worse** — 138.4/138.0 s against
108 s unsorted, at identical CPU — because rayon hands out contiguous index ranges and a full sort
concentrates all the expensive work in one block, while genomic order interleaves cheap and expensive
loci. Moving only the top `current_num_threads()` loci to the front and leaving the rest in genomic
order gives 82.95/82.90 s.

Parallel scaling itself is fine and was never the problem: on a 4,000-locus subset, speedup is
1.0/2.0/3.9/7.6/14.4/25.2 on 1/2/4/8/16/32 threads with CPU flat.

| | before | after |
|---|---|---|
| solve wall (PacBio, 16 threads) | ~130 s | 83 s |
| solve CPU | 1318 s | 818 s |
| worst locus | 104.7 s | 67.1 s |
| peak memory | 2113 MB | 2063 MB |

Scheduling costs ~4% CPU (785 → 818 s) for the index tagging and re-sort, and buys 25 s of wall.

**Not done, and why.** SQUAREM was considered and deferred: it is not bit-identical by construction, so
it would require regenerating every accuracy number, and until the critical-path locus is cheaper the
wall-clock return is capped. The DP's own state expansion is now 41% of that locus and it is
memory-bound (805 MB for 16.4 M states); cutting the state count is the next real lever.

## 2026-09-10 — No prior bonus for annotated transcript ends; the confirmation rule already binds

A penalty on novel transcript ends (`--lambda-end`) is equivalent to a bonus for annotated ones, and
it has defaulted to 0. Swept over 0, 0.5, 1, 2, 4 on both the PacBio simulation and the real WTC11
transcriptome (`scripts/lambda_end_sweep.sh`, `python/lambda_end_report.py`), it does essentially
nothing: simulated exact-5' end accuracy moves 0.8885 to 0.8886, real 5' in-peak rate 0.7583 to
0.7582. Pushed to 20 nats on real data it removes 123 of 3,444 reported transcripts carrying a novel
end, 3.6%.

The flag is wired (`PenaltyConfig::lambda_end`, applied per novel end in the path penalty); it simply
has nothing to act on. The calibrated end-confirmation rule admits a novel end only when the observed
pile-up exceeds what truncation of a containing transcript would produce, and a novel end that clears
that test carries far more likelihood than 20 nats. Keep the default at 0 and prefer the
data-calibrated test to an asserted prior.

**Related, and now in the paper.** End accuracy measured against a simulator is not a measurement of
end placement: the simulator draws transcripts from an annotation, so a simulated transcript's true
end is an annotated end and copying the annotation is right by construction. Bambu reaches 99.9%
exact 5' ends there against our 96.0%. On real data, where the annotation's end need not be the one
used in the sample, the calls where isobath moves an end have higher CAGE support than the calls where
it keeps one (0.962 vs 0.859), while for IsoQuant moving an end lowers support (0.822 vs 0.894).

## 2026-09-10 — Closing the end-placement gap with Bambu: what worked, and what only worked on the simulator

Bambu reports novel transcript ends exactly right 98.2% of the time on the PacBio simulation against
our 5.1%. Chasing that produced one real fix, one bug fix, and one improvement that turned out to be
an artifact.

**Diagnosis.** Bambu is not copying the annotation: only 4.0% of novel truth 5' ends coincide with any
annotated transcript's end. Of the novel transcripts whose 5' end we reported wrongly, 98.3% had a
true end that was not a segment boundary at all, so the model was never offered it. That also explains
the earlier null result from `--lambda-end`: a penalty can only choose among ends that exist.

**Fix 1, kept: report the modal position, not the window anchor.** Read ends are clustered by finding
the position whose ±10 bp window holds the most reads. The anchor of the best window is not an
estimate of an end, and half of all non-exact 5' errors were exactly 10 bp, the half-width. The graph
is still built on the anchor; the modal position is carried through as the reported coordinate.
Simulation novel exact 5' 0.051 → 0.640 and exact 3' 0.130 → 0.528, with intron-chain F1, novel
precision and novel recall unchanged to four decimals. **Moving the graph itself onto the mode was
tried first and costs 1.4 F1 points, 12 points of novel precision and 10 of novel recall.** On real
data this fix is neutral: novel 5' CAGE support 0.7613 → 0.7667, 3' 0.7836 → 0.7811.

**Fix 2, kept: `end_snap_tol` was doing two unrelated jobs.** It set both the distance at which a read
cluster is discarded in favour of an annotated end and the distance at which a read attaches to an
admissible end. The first wants to be strict, the second generous. Tightening the shared parameter to
5 collapsed novel precision from 0.94 to 0.68 because read attachment broke. Split into
`end_cluster_tol`; with both at 50 behaviour is unchanged.

**Not adopted: tightening `end_cluster_tol`.** On the simulation it looks compelling — novel exact 5'
0.640 → 0.808 at tolerance 5, with novel precision and recall also improving. On real WTC11 it is
monotonically mildly harmful: novel 5' CAGE support 0.767 → 0.751 → 0.737 at 50/20/5, and novel calls
fall from 2,417 to 2,262. An annotated start usually sits inside a real CAGE peak, so snapping to it
is right on real data; in the simulation the annotation *is* the truth, so admitting our own cluster
wins by construction. Default stays at 50. **This is the second time a simulation-only end improvement
nearly shipped; end parameters must be validated on real data.**

**Consequence for evaluation.** Exact-base end agreement overstates differences that the orthogonal
data cannot resolve. On the simulation the whole Bambu gap sits below 10 bp: by 25 bp we are equal
(0.995 vs 0.994) and by 50 bp ahead (0.998 vs 0.997), on 5,001 novel transcripts against their 3,223.
Report the tolerance curve rather than a single exact-base number.

## 2026-09-11 — End placement: gap with Bambu closed

`refine_from_reads` in `crates/isobath/src/solve_loci.rs`. Once a path is selected, its ends are
re-estimated from the anchored read classes compatible with it, using the 20th/80th percentile order
statistics Bambu computes per read class. Reads now retain their aligned span before snapping
(`ReadObs::gstart/gend`), aggregated per class into `ReadClass::gstart_q/gend_q`.

| PacBio simulation, novel transcripts | before | after | Bambu |
|---|---|---|---|
| exact 5' | 0.640 | 0.979 | 0.982 |
| exact 3' | 0.528 | 0.709 | 0.703 |
| within 10 bp, 5' | 0.792 | 0.987 | 0.990 |
| novel transcripts found | 4,976 | 4,976 | 3,223 |

Discovery unchanged: intron-chain F1 0.9645 → 0.9643, novel precision 0.9377 both, novel recall
0.8008 → 0.8012; full-match F1 0.9606 → 0.9614. Verified on real WTC11 (novel 5' CAGE 0.767 → 0.773,
3' poly(A) 0.781 → 0.798), which matters because three earlier end changes improved simulation and did
not transfer.

Joint discovery-and-ends F1 over all 5,790 novel truth transcripts, by end tolerance: isobath
0.624/0.863/0.874/0.886/0.891 at w=0/5/10/25/50 against Bambu 0.464/0.650/0.658/0.665/0.667. The
curves no longer cross; previously Bambu led below 10 bp.

**Diagnosis, for the record.** Three hypotheses were disproved before the right one: a prior favouring
annotated ends (does nothing — a penalty can only choose among ends that exist), relaxed admissibility
thresholds (slightly worse), and "Bambu only reports what it saw end to end" (false — it is at 0.981
on transcripts not spanned by two reads). The cause was that admissible ends are shared across a
locus: among novel calls with a wrong 5' end, 69% reported a coordinate another isobath transcript also
reported, against 8.5% for Bambu.

**Still to do:** the paper's end-placement section and Figure 4 carry pre-fix numbers; Nanopore has not
been re-measured.

## 2026-09-11 — Red-team synopsis written

`docs/RED_TEAM_SYNOPSIS.md`, mirrored to the scripts repo. Method, code map, data locations,
evaluation suite, current results, the end-placement campaign, and the seven failure modes that have
each produced a wrong claim at least once in this project.
