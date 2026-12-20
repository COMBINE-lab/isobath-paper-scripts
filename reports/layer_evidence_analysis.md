# Identification-layer evidence analysis (multi-agent, 2026-09-07)

# Decision memo: identification-layer evidence rules and contained end-variants

Sources: analyst reports (depleted-anatomy, rules-tradeoff, pacbio-contained-novel) with skeptic verdicts; `docs/decision_log.md`; `reports/annotation_recovery_layer.md`; current `crates/isobath/src/solve_loci.rs` (13:20) and the PacBio `layer_L2` run. Skeptic-corrected numbers are used and marked (*corr.*). Per-candidate rates below count annotated candidates with >= 1 compatible read, lambda 8 / g0, held-out panels.

## 1. What the false identifications of unexpressed annotated isoforms rest on

**They are not marginal calls.** ONT: 136/1,293 depleted candidates identified (10.5%; 7.9% of the 1,721 targets by candidate, 8.4% = 145/1,721 by intron-chain GTF matching). Median n_unique 6 (44% have >= 10), median LRT 41 nats against Delta ~2.7; true identifications have median n_unique 25, LRT 203. PacBio: 24/423 (5.7%; 0.7% of 3,527 targets by candidate, 2.1% by GTF), median n_unique 2, LRT 12.9.

**Alt-chain ambiguity: none.** Zero of 136 ONT and 0 of 24 PacBio candidates owe uniqueness to alternative chains (only 41 of 214k ONT classes carry alts). **Positional support: none by construction** (identification requires n_unique >= 1); positional-only depleted candidates sit at the representative tier (175 ONT, 21 PacBio) and are the -rep tier's problem (0.189 / 0.028 depleted rate), not -id's.

**Source of the unique reads** (read-level trace; *corr.* to the 124/136 ONT candidates where the builder's n_unique is reproduced exactly, 9,479 reads):
- ~80% are junction-exact reads of an expressed **novel** LRGASP isoform (ENSMUST) that is not a fitted candidate (on the full trace: 51% source path not in the locus graph, 35% in the graph but never selected). Only 32% of in-locus novel truths are in the ONT graph.
- 8.1% are reads of an expressed annotated sibling whose alignment overruns an exon boundary by 1-4 bp into a micro-segment only the depleted isoform has.
- 4.5% reads of an annotated expressed transcript that is not a candidate.
- 7.4% junction-error reads (intron retention, <= 5 bp splice-site shifts landing on the depleted isoform's annotated site, exon skips).

Per candidate (ONT): 93 (68%) rest entirely on reads of a non-candidate transcript, 22 (16%; 1.3% of targets) entirely on junction errors, 21 mixed. PacBio inverts: 15/24 rest on junction errors (10 are <= 5 bp splice shifts), 9 on absorbed reads. Locus-level: 55/136 ONT false passes are in loci with an unfitted expressed novel (a lower bound; a spot check found cross-locus spill-over), and 27/28 false passes in single-candidate loci are of this kind. The false-pass rate *falls* with the number of annotated candidates K (74% at K=1, 16-23% at K=2, <= 9% at K >= 3), so this is not a multiple-testing signature; EBIC changes ONT 10.5% -> 10.0%.

**Why decoys look benign (0.4% / 3.3%):** truncation decoys have n_unique = 0 by construction and skip/combo decoys are variants of an expressed, fitted source; real depleted isoforms are parents/siblings of unfitted novels. The depleted control is the operative null; it should be reported split as junction-error-supported ~1.3%, absorbed-from-non-candidate ~5.5%, mixed ~1.2% of ONT targets.

## 2. Recommended identification rule

**Keep `lrt > Delta AND n_unique >= 1` as the default on both datasets; keep n_unique >= 1 mandatory on both.** Reasons, with numbers (both analysts' tables reproduced exactly by the skeptics):

- Every count/LRT threshold is dominated on ONT because the false calls carry real reads. Effects on the ONT sparsify panel (depleted removed / true lost of 2,004, known-recall points): min_unique >= 2: -24 / -113 (5.1 pts); lrt > 2Delta: -15 / -27 (1.2); lrt > 4Delta: -37 / -98 (4.4); lrt > 8Delta: -52 / -218 (9.8). No rule reaches 5% on the raw ONT null above recall ~0.71 (*corr.*: lrt > 16Delta & u >= 1 gives 5.1% at 0.708).
- On the main ONT L1 panel `lrt > 4Delta & u >= 1` removes 19 unexpressed calls (172 -> 153) at the cost of 152 expressed calls (3,426 -> 3,274; known recall 0.877 -> 0.838), i.e. ~2 F1 points against Bambu's 0.891. That is the wrong side of the trade for the headline table.
- PacBio differences (24 vs 14 vs 7 of 423) are within binomial noise (*corr.*). LRT-only rules are excluded on both datasets: `lrt > 8Delta` alone passes 20% of PacBio trunc5 decoys and 35% of ONT trunc5 decoys, contradicting the standing decoy-calibration decision.
- Fraction rules (n_unique/n_compatible) and EBIC are dominated everywhere; do not adopt.

**Fallback if the owner wants a <= 5% controllable-null number:** the single common rule `lrt > 4Delta & n_unique >= 1` (`--identify-delta 4`). Effect: ONT depleted 136 -> 99/1,293 (10.5% -> 7.7%; 4.8% on the "clean" null without an unfitted novel in the locus; ~6.3% by the intron-chain metric, (145-37)/1,721), sparsify recall 0.870 -> 0.827; PacBio depleted 24 -> 14 (5.7% -> 3.3%), expressed calls 4,022 -> 4,011 (0.926 -> 0.924). I recommend reporting the k-curve in the controls section rather than changing the default.

**Where the gain actually is (structural, ONT):** the 68% absorbed-read stratum is a candidate-set gap. Options, none adoptable on the analysis alone:
1. Terminal-segment rule in the builder (ignore a read's terminal segment covered by < 5 bp unless the read end sits on an annotated end): removes 25 of the existing 136 ONT / 4 of 24 PacBio false calls at 0 / 4 true lost, **but** (*corr.*) the gain side is unmeasured: the rule also creates unique reads (662/2,004 true and 21/136 depleted ONT candidates gain reads), and 198 depleted + 247 unexpressed ONT candidates with LRT > Delta and n_unique = 0 would flip to "identified" on one gained read. Net effect unknown; the naive variant costs 302 PacBio true calls.
2. End clusters within snap_tol (5 bp) of a splice site should not become admissible ends (62/120 inspected overrun reads were snapped onto such a cluster).
3. Extend `ambig_shift` alternatives (currently 3 bp, annotated junctions only) to any supported junction within +-5 bp: upper bound -10/24 PacBio, -31/136 ONT; cost unmeasured.
4. Force high-read in-graph novel paths into the identification candidate set (13 ONT false calls would become correct novel calls); the 33 from paths not in the graph need builder work.

## 3. Contained novel end-variants on PacBio

Finding (reproduced exactly): the containment rule excluded 1,365 novel-chain PacBio candidates; 771 duplicate an already-called chain; the decision set is 594 (83 TRUE covering 51 unrecovered truths = the report's 47/48, 511 FALSE), all with n_unique = 0, so discrete evidence cannot help. The separators are properties of the internal end: distance from the container end (AUC 0.89; FALSE median 65 bp, TRUE 265), pile-up ratio (AUC 0.87; FALSE median 1.0), and coincidence with a container splice site (491/510 FALSE vs 36/82 TRUE within 10 bp; BAM spot check confirms the lost-short-first-exon mechanism).

**Recommended rule (rule G):** test only the end(s) that differ from the container; every internal end (*corr.*: min over both ends) must have ratio > ratio*, lie >= 100 bp inside the container, and be > 10 bp from any container splice site; ratio* = calibrated q95 unless degenerate (> 20), then a fixed floor of 3. Projected held-out effect: +24 truths (36 TP / 6 FP; skeptic's implementation 34 / 4 / 23), novel recall 0.875 -> 0.890, novel-call precision 0.621 -> 0.625, F1 0.9423 -> 0.9433; noconfirm would give 0.905 recall at precision 0.529.

**Status: this rule is already implemented and run.** `solve_loci.rs` (13:20) carries `--end-ratio-max-calibrated 20`, `--end-ratio-floor 3`, `--end-min-dist 100`, `--end-splice-tol 10` with internal-end-only semantics, and `pacbio/layer_L2` used ratio* = 3 (calibrated 2,804). Dev-panel result (eval_dev, lambda 8 g0, -rep): novel recall 0.857 -> 0.864, novel-call precision 0.612 -> 0.621, F1 0.9424 -> 0.9440, known recall unchanged (0.968); noconfirm on dev gives 0.888 / 0.597 / 0.934. -id is unchanged, as expected. The held-out eval was launched (report.log) and should be checked before the table is updated.

Do **not** adopt the larger option (`lrt > 100 Delta OR rule B, container not annotated`, +47 truths, F1 0.9443): it needs the fit before exclusion and its cleanliness depends on a benchmark artifact (no true novel here is a truncation of an annotated transcript).

**ONT:** the ONT decision set has 3 TRUE / 465 FALSE (2 truths); a fixed floor would admit 0 TP / 32 FP, but ONT's calibrated ratio* (6.9, sparsify 7.5) is below 20 so the floor never applies, and the calibrated rule with the distance condition admits 0/0. Not harmful on the admission side. Caveat below.

## 4. Code changes

- Identification rule: none. `--identify-delta` already accepts a multiplier and `--min-unique` defaults to 1; the k-curve for the paper is a flag sweep.
- Containment: done in `solve_loci.rs`; remaining work is an ONT rerun with the new defaults (`layer_L2` ONT) plus PacBio held-out eval, and a re-run of the sparsify/decoy controls under the final flags.
- Builder experiments (`crates/isobath-locus/src/lib.rs`): (a) terminal-segment overlap rule in chain assignment with the annotated-end exception; (b) no admissible end within `snap_tol` of a splice site; (c) `ambig_shift` onto supported junctions; (d) widen the clipped-exon test to ~10 bp tolerance. Each requires rebuilding loci and re-running the layer and the sparsify control end-to-end; run as one ONT ablation (L3) with the depleted rate and known recall as the two readouts, and adopt only if the net depleted rate falls at <= 1 point of known recall.
- Identification candidate set (`solve_loci.rs`): forced evaluation of in-graph novel paths above a read threshold, analogous to forced annotated paths.

## 5. Residual risks

- ONT's 8.4% cannot be reduced by evidence rules; it is honest to present it as a candidate-generation limit (novel truth in graph 32%). Reviewers will see it next to Bambu's 26.4% and StringTie3's 11.2%.
- The new `end_min_dist` / `end_splice_tol` conditions also apply on ONT and can *remove* previously confirmed ends; this side was not measured (analyst C only measured admissions). The ONT L2 rerun must be compared to L1 before the ONT table is refreshed.
- `ratio_polya_star = 0` on ONT (poly(A) 3' ends with >= 3 poly(A) reads are effectively auto-confirmed) and the PacBio poly(A) floor of 3 were not analysed.
- Rule-G thresholds (3, 100 bp, 10 bp) were tuned on the held-out panel; the dev panel confirms the direction and magnitude but the held-out number is the tuned one.
- PacBio depleted counts (24 / 14 / 7) and the ONT contained-variant conclusion (3 TRUE candidates) rest on small n.
- The structural fixes all act on the builder; their net effect, including the newly created unique reads, is unmeasured until L3 runs.
- Implied metrics for re-admitted variants add calls to a fixed set without refitting; the noconfirm run lost 28 known truths through family changes, which the L2 run (not the projection) captures.

## Appendix: analyst reports and skeptic verdicts

### depleted-anatomy

**Summary.** The false identifications of read-depleted isoforms in the sparsification control are not, in the main, low-evidence calls: on ONT the 136 identified depleted annotated candidates (λ8 g0, held-out panel; 145 by intron-chain match incl. 3 novel paths and 11 same-chain annotated ids) have median 6 "unique" reads (44% have ≥10, up to 1,013) and median LRT 41 nats (15 Δ), so no count/LRT threshold separates them from true identifications (2,004; median 25 unique reads) at acceptable cost. Read-level tracing (builder rules re-implemented; n_unique reproduced exactly for 124/136 ONT and 23/24 PacBio candidates) shows that 86% of the 14,589 ONT unique reads are junction-exact reads of expressed *novel* LRGASP isoforms (ENSMUST) that are not in the candidate set (51% source path not in the graph, 35% in the graph but never selected), 5% are reads of an annotated candidate sibling whose alignment overruns an exon boundary by 1-4 bp into a micro-segment that only the depleted isoform has, and only 5.2% are junction-error reads (intron retention 413, splice-site shift ≤5 bp 300, 6-10 bp 29, exon skip 11); per candidate, 93/136 (68%) rest entirely on genuine reads of a non-candidate transcript, 22 (16%, 1.3% of targets) entirely on junction errors, 21 mixed. On PacBio the picture inverts: 15/24 false identifications are junction errors (10 of them ≤5 bp splice-site shifts that land exactly on the depleted isoform's annotated junction; 44% of unique reads are error reads) and 9 are absorbed reads of non-candidate isoforms. The only rule found with a favourable trade-off is structural, not a threshold: not counting a read's terminal segment when it is covered by <5 bp and the read end is not an annotated transcript end removes 25/136 ONT (18%) and 4/24 PacBio false identifications at a cost of 0/2,004 and 4/4,022 true ones, whereas min_unique ≥2 removes 24 ONT false calls at a cost of 113 true (5.1 known-recall points).

**Tables.**

### T1. Depleted (zero-read) vs true annotated candidates in held-out panel loci, λ8 g0 (rows = distinct annotated candidates; denominators in header)

| dataset | status | n candidates | identified | representative | member | none |
|---|---|---|---|---|---|---|
| ONT | depleted (targets) | 1,293 | 136 (10.5%) | 175 | 66 | 916 |
| ONT | true expressed, non-target | 2,304 | 2,004 (87.0%) | 112 | 38 | 150 |
| ONT | unexpressed non-target | 1,160 | 129 | 208 | 118 | 705 |
| PacBio | depleted | 423 | 24 (5.7%) | 21 | 1 | 377 |
| PacBio | true expressed | 4,342 | 4,022 (92.6%) | 271 | 1 | 48 |
| PacBio | unexpressed non-target | 129 | 11 | 4 | 0 | 114 |

Reconciliation with eval/depleted_rates.tsv (intron-chain match): ONT 145 identified rows = 131 depleted annotated candidates (5 of the 136 are single-exon) + 3 novel paths + 11 other annotated ids sharing the chain; PacBio 73 = 24 + 26 novel paths + 23 same-chain annotated ids.

### T2. Evidence of identified candidates (medians; q25-q75)

| dataset | set | n | lrt | Δ | n_unique | n_compatible | n_unique/n_compatible | n_unique=1 | n_unique≥10 | LRT/Δ ≤2 | LRT/Δ ≤4 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| ONT | depleted identified | 136 | 41 (10.6-258) | 2.7 | 6 (2-45) | 101 (44-313) | 0.11 (0.03-0.64) | 24 (18%) | 60 (44%) | 15 (11%) | 37 (27%) |
| ONT | true identified | 2,004 | 203 (59-798) | 2.6 | 25 (7-110) | 100 (38-316) | 0.50 (0.10-1.0) | 113 (6%) | 1,380 (69%) | 27 (1.3%) | 98 (4.9%) |
| ONT | depleted representative | 175 | 12 | 2.7 | 0 | 98 | 0.000 | - | - | - | - |
| PacBio | depleted identified | 24 | 12.9 (7.5-33) | 3.0 | 2 (1-6.5) | 3 (1-15) | 1.0 (0.74-1.0) | 9 (38%) | 3 | 3 (13%) | 10 (42%) |
| PacBio | true identified | 4,022 | large | 2.9 | >100 | - | - | 13 (0.3%) | 3,082 (77%) | 1 | 9 |

Class-based uniqueness (loci.jsonl, reproduces n_unique exactly for 100% of rows): alternative-chain-only uniqueness 0/136 ONT, 0/24 PacBio (only 41 of 214k ONT classes carry alts). Distinct unique classes = 1 for 36/136 ONT depleted (139/2,004 true); distinct unique chains = 1 for 54/136 (306/2,004). ≥1 full-length (at_start & at_end) unique read: 48.5% depleted vs 55.6% true (ONT); chain-exact unique read 1.5% vs 19.1%.

### T3. Source of the unique reads behind identified depleted candidates (read-level; ONT 14,589 reads / 136 candidates; PacBio 347 / 24)

| read category (exact junction match to simulated source) | ONT reads | ONT share | PacBio reads | PacBio share |
|---|---|---|---|---|
| novel truth isoform (ENSMUST), not a candidate | 12,526 | 85.9% | 156 | 45.0% |
| ... of which source path not in locus graph / in graph but not selected | 7,485 / 5,041 | 51% / 35% | 156 / 0 | |
| annotated candidate sibling, read consistent with source but incompatible with its graph path (1-4 bp exon-boundary overrun into a micro-segment) | 772 | 5.3% | 34 | 9.8% |
| annotated expressed transcript, not a candidate | 515 | 3.5% | 4 | 1.2% |
| junction error: intron retention | 413 | 2.8% | 3 | 0.9% |
| junction error: splice-site shift ≤5 bp | 300 | 2.1% | 26 | 7.5% |
| junction error: shift 6-10 bp (+retention) | 29 | 0.2% | 5 | 1.4% |
| junction error: exon skip (+retention/other) | 11 | 0.1% | 122 | 35.2% |
| junction error: other | 9 | 0.1% | 0 | |
| all junction errors | 764 | 5.2% | 153 | 44.1% |

Junction-error reads: 44% (ONT) / 100% (PacBio) of shifted junctions coincide exactly with a junction of the depleted isoform that the source lacks; the builder's site snapping moved the junction in only 2.7% / 1.3% (the shift is in the alignment itself).

### T4. Per-candidate anatomy

| dataset | kind | n | median n_unique | notes |
|---|---|---|---|---|
| ONT | all unique reads from a non-candidate source | 93 (68%) | 6 | mechanism: sibling overrun 62, source truth path not in graph 22, in graph but not selected 9 |
| ONT | all unique reads junction errors | 22 (16%) | 2.5 | main error: splice shift ≤5 bp 12, other 4, exon skip 3, IR 1, shift 6-10 1, >10 1 |
| ONT | mixed (mostly shared) | 21 (15%) | 44 | 11 source-not-in-graph, 6 overrun, 4 not-selected |
| PacBio | all junction errors | 15 (63%) | 1 | splice shift ≤5 bp 10, exon skip+IR 2, shift 6-10 2, other 1 |
| PacBio | all from non-candidate source | 9 (37%) | 5 | overrun 5, not in graph 2, not selected 2 |

Near-duplicate structure: 16/136 ONT and 10/24 PacBio identified depleted isoforms have the same number of introns as an expressed non-target transcript with every intron within 10 bp; P(identified | such near-dup) = 0.35 (ONT) / 0.21 (PacBio) vs 0.07 / 0.05 for structurally distinct depleted isoforms. Relation of the depleted intron chain to its main source: ONT 29 contiguous sub-chain of the source (source has extra terminal exons), 18 differ only by ≤10 bp shifts, 82 differ by ≥1 intron >10 bp / novel exon.

### T5. Survival of false (depleted) vs true identifications under count/LRT rules (ONT: depleted 136, unexpressed non-target 129, true 2,004; known-recall denominator 2,232. PacBio: 24 / 11 / 4,022; denominator 4,406)

| rule | ONT depleted kept | ONT unexpressed kept | ONT true lost (recall pts) | ONT known-call precision | PacBio depleted kept | PacBio true lost (pts) |
|---|---|---|---|---|---|---|
| baseline (unique ≥1, LRT>Δ) | 136/136 | 129/129 | 0 | 0.883 | 24/24 | 0 |
| (a) min_unique ≥2 | 112 | 110 | 113 (5.1) | 0.895 | 15 | 13 (0.3) |
| (b) min_unique ≥3 | 99 | 104 | 219 (9.8) | 0.898 | 9 | 32 (0.7) |
| (c) unique reads from ≥2 classes | 100 | 107 | 139 (6.2) | 0.900 | 8 | 267 (6.1) |
| (c') ≥2 distinct chains | 82 | 92 | 306 (13.7) | 0.907 | 6 | 1,262 (28.6) |
| (d) LRT > 2Δ | 121 | 126 | 27 (1.2) | 0.889 | 21 | 1 (0.02) |
| (d) LRT > 4Δ | 99 | 117 | 98 (4.4) | 0.898 | 14 | 11 (0.25) |
| LRT > 8Δ | 84 | 101 | 218 (9.8) | 0.906 | 7 | 21 (0.5) |
| (a)+(d) 2Δ | 106 | 109 | 122 (5.5) | 0.898 | 14 | 13 |
| (b)+(d) 4Δ | 90 | 101 | 241 (10.8) | 0.902 | 9 | 32 |
| ≥1 chain-exact unique read | 2 | 21 | 1,622 (72.7) | 0.943 | 6 | 37 (0.8) |

### T6. Structural rule: ignore a read's terminal segment when the read covers < k bp of it (read-level re-implementation; cost from all true identifications)

| variant | k | ONT false removed /136 | ONT true lost /2,004 (pts) | PacBio false removed /24 | PacBio true lost /4,022 (pts) |
|---|---|---|---|---|---|
| naive | 3 | 38 | 20 (0.9) | 4 | 185 (4.2) |
| naive | 5 | 52 | 33 (1.5) | 6 | 302 (6.9) |
| naive | 10 | 56 | 44 (2.0) | 6 | 411 (9.3) |
| keep if read end sits on any admissible end (atend) | 5 | 15 | 0 | 2 | 4 (0.1) |
| keep only if read end sits on an ANNOTATED end (annend) | 3 | 16 | 0 | 3 | 4 (0.1) |
| annend | 5 | 25 | 0 | 4 | 4 (0.1) |
| annend | 10 | 27 | 2 (0.1) | 4 | 4 (0.1) |

The naive rule fails on PacBio because true full-length reads distinguish end-variant siblings through 1-2 bp TSS/TES micro-segments at annotated ends; of 120 inspected ONT overrun reads, 62 end within ≤5 bp of a junction site on a read-start cluster that had become an admissible end, 75 end on an annotated end 1-4 bp beyond a neighbouring transcript's end.

**Method.** All scripts and intermediate tables are under /tmp/claude-13757/-scratch1-txp-discovery-recomb2027/5f8fb204-5ef1-4e7e-b51b-6401e9329b55/scratchpad/analystA/ (no project file modified). Inputs: experiments/controls/sparsify/{ont,pacbio}/oracle/solve.identify.tsv (λ8, prior g0, loci in eval/panel_heldout.tsv), targets.txt, oracle/loci.jsonl (grep-extracted lines for the 1,650 ONT / 2,644 PacBio panel loci with identified rows -> {ds}.loci.sub.jsonl), oracle/truthcheck.tsv, reads.bam, ground_truth/{ONT,PacBio}.simulated.read_to_isoform.tsv.gz, truth_expressed.gtf, experiments/gate_minus1B/pacbio/baselines/annotation.gtf.
- step1.py: tier x status tables and lrt/Δ/n_unique/n_compatible quantiles ({ds}.annotated_candidates.tsv; logs step1.{ds}.log).
- step2.py: intron-chain reconciliation with depleted_rates; class-based uniqueness (fitted set = identify rows of the locus with excluded==False and n_compatible>0; class compatible iff chain or an alt is a contiguous sub-array of the path; unique iff compatible with the candidate only) -> {ds}.identified_uniqueness.tsv with n_unique_classes, n_unique_chains, alt-only counts, full-length/chain-exact unique reads; reproduces n_unique and n_compatible exactly for every row.
- step3c.py: read-level reproduction of the builder (crates/isobath-locus/src/lib.rs): primary alignments with MAPQ>=1 and ts-strand matching the locus, junction sites snapped to segment boundaries within 5 bp and required to be a graph junction (edges are labelled "Adjacent" whenever ids are consecutive, so junctions were derived from coordinates), read ends snapped to source/sink positions within 50 bp, chain = all segments overlapped by >=1 bp; unique reads then looked up in read_to_isoform and compared to the source's exons with exact intron matching (raw alignment introns), retention check, error typing (shift <=5, 6-10, exon skip, spurious intron, other), plus source status (novel/annotated, fitted candidate or not, truthcheck in_graph, path relation). Outputs {ds}.depleted.unique_reads.tsv, {ds}.depleted.unique_cands.tsv; also a 150-candidate sample of ONT true identifications with n_unique<=5 ({ds}.true.*; 96% of their unique reads are junction-exact reads of the transcript itself).
- step4.py: rule survival on the class-based table (step4.log). step5_neardup.py: nearest expressed non-target transcript by intron shifts ({ds}.depleted_neardup.tsv). step6.py: per-candidate mechanism table ({ds}.depleted.per_candidate.tsv, step6.log). step9: chain relation to source (final_table.tsv).
- step7_overhang.py (variants naive / minlen / endaware / atend / annend) recomputes unique reads for every identified candidate (depleted and all true) after dropping small-overlap terminal segments; step10_cost.py / step10b_cost.py convert to the cost table (step10b.log). step11.log: inspection of the boundaries the overrun reads sit on.

**Recommendation.** 1. Do not raise the evidence thresholds. Every count/LRT rule tested is dominated: on ONT, min_unique>=2 removes 24/136 false identifications (depleted rate 8.4% -> ~6.6%) but loses 113/2,004 true ones (-5.1 known-recall points); min_unique>=3 or LRT>4Δ remove ~37 at -4.4 to -9.8 points; LRT>2Δ is nearly free (-1.2 points) but removes only 15. On PacBio LRT>4Δ or min_unique>=2 remove 10/24 at <=0.3 points, but the absolute gain (0.2% of targets) is negligible. Keep min_unique 1 and Δ = ½ log N; if anything, LRT>2Δ is the only threshold with a defensible ratio (ONT 15 false vs 27 true).
2. Report the control correctly: only 22/136 ONT (1.3% of the 1,721 targets) and 15/24 PacBio (0.4%) false identifications rest on junction-error reads; 93/136 ONT rest entirely on junction-exact reads of an expressed isoform that is missing from the candidate set (mostly LRGASP novel ENSMUST isoforms whose structure differs from the depleted human isoform by a few bp or one terminal exon). Those calls are not evidence noise but candidate-set gaps, and the 8.4% headline should be split accordingly (junction-error-supported ~1.3%, absorbed-from-non-candidate ~5.5%, mixed ~1.2%).
3. Code change with measured effect (chain assignment in isobath-locus chain_of / class collapse): do not let a read's terminal segment count when the read covers < 5 bp of it, unless the read end sits exactly on an annotated transcript end. Measured on the same reads: ONT -25/136 false identifications (8.4% -> ~6.9%) at 0/2,004 true lost; PacBio -4/24 at 4/4,022 lost (0.1 points). The naive version (no annotated-end exception) removes 52 ONT false calls but costs 302 PacBio true identifications (6.9 points) because 1-2 bp TSS/TES micro-segments at annotated ends are what distinguishes end-variant siblings; keep that exception.
4. Second builder change to test (not measured here, mechanism quantified): read-end clusters that lie within snap_tol (5 bp) of a splice site should not become admissible ends (or should be merged onto the splice site) - 62 of 120 inspected overrun reads had been snapped onto such a cluster, which turned a 1-4 bp alignment overrun into an at_start/at_end observation for the depleted isoform. Expected to convert most of the remaining 27 'sibling-overrun' ONT false calls (62 mechanism-attributed candidates in total, 25 already removed by rule 3).
5. Splice-shift ambiguity: on PacBio 10/24 and on ONT 31 (main error type) false identifications are carried by reads whose junction is shifted 2-5 bp from the source's junction onto the depleted isoform's annotated site. The existing ambig_shift alternative-chain mechanism only generates alternatives onto annotated junctions; extending it to any supported junction within ±5 bp (so such a read is compatible with both candidates and no longer 'unique') targets exactly these calls; expected upper bound -10/24 PacBio, up to -31/136 ONT, cost to be measured (true identifications that rely on a genuine 2-5 bp alternative site would lose uniqueness).
6. Candidate generation: 33 ONT false calls (22 all-shared + 11 mixed) come from novel isoforms whose truth path is not in the graph (novel end/exon not admitted) and 13 (9+4) from in-graph paths the search never selected. The identification layer only scores annotated ∪ selected paths; forcing evaluation of high-read novel paths in the graph (as is already done for annotated paths) would let those 13 become correct novel calls instead of being absorbed by the depleted annotated sibling.

**Caveats.** (1) The read-level chain inference is a re-implementation of the Rust builder, not the builder itself: n_unique is reproduced exactly for 124/136 ONT and 23/24 PacBio depleted candidates and 1,654/2,004 (ONT) / 3,800/4,022 (PacBio) true candidates; discrepancies (aggregate ONT 14,589 vs 10,782 unique reads) come from a few loci where reads overlapping two loci are assigned differently and from the site-canonicalisation tie-breaks, so the overhang-rule costs in T6 are approximate (the variant costs of 0-4 true identifications are robust in sign; the naive-rule PacBio cost is large under any reading). (2) Source-consistency uses exact intron equality on the raw alignment; a real 1-2 bp shift in the simulated alignment is counted as a junction error even when the builder later snaps it, which is the intended definition here (2.7% of ONT error reads were moved by the snap). (3) Unique-class/unique-read analyses treat 'fitted candidate set' as the identify rows with excluded==False and n_compatible>0 (which reproduces n_unique exactly); representative/member-tier depleted calls (175/66 ONT) have 0 unique reads by construction and were not traced. (4) The 129 ONT / 11 PacBio identified unexpressed non-target annotated candidates are also false calls and are shown in T5 but were not read-traced. (5) PacBio read tracing was done for all 24 depleted identifications (not a 30-sample) but no PacBio true sample was traced; ONT true-sample tracing was 150 candidates with n_unique<=5. (6) The near-duplicate analysis compares intron chains only (no end coordinates). (7) Known-recall point conversions use the held-out panel denominators 2,232 (ONT) and 4,406 (PacBio) known truths remaining after depletion. (8) Some mechanism categories overlap (a sibling-overrun read is exactly consistent with its source but incompatible with the source's graph path; a novel source 'not in graph' is a graph-construction miss, not an alignment error); mixed candidates were attributed to the majority read category.

**Skeptic verdict (refuted=True).** RE-DERIVED (own pandas on experiments/controls/sparsify/{ont,pacbio}/oracle/solve.identify.tsv, lambda 8 / prior g0, loci restricted to eval/panel_heldout.tsv, status from targets.txt vs ground_truth/expressed_ids.txt; script at /tmp/claude-13757/-scratch1-txp-discovery-recomb2027/5f8fb204-5ef1-4e7e-b51b-6401e9329b55/scratchpad/reviewer/rederive.py and check2.py).

HELD EXACTLY: (1) T1 tier x status: ONT depleted 1,293 = 136 identified / 175 rep / 66 member / 916 none; true non-target 2,304 = 2,004 / 112 / 38 / 150; unexpressed 1,160 = 129 / 208 / 118 / 705. PacBio 423 = 24/21/1/377; 4,342 = 4,022/271/1/48; 129 = 11/4/0/114. No duplicate (locus, annotated_id) rows, so 'distinct candidates' = rows. (2) T2: ONT depleted identified median lrt 41.3 (10.6-258), n_unique 6 (2-45), n_compatible 101, n_unique=1: 24, >=10: 60, LRT<=2Δ 15, <=4Δ 37; true 203 (59-798), 25 (7-110), 100, 113, 1,380, 27, 98. PacBio depleted 12.9 (7.5-33), 2 (1-6.5), 3, 9, 3, 3, 10. (3) T5 every row: min_unique>=2 keeps 112/136 dep, 110/129 unexp, loses 113/2,004 true (5.1 pts), precision 0.883->0.895; >=3: 99/104/219 (9.8); LRT>2Δ 121/126/27 (1.2), 0.889; >4Δ 99/117/98 (4.4), 0.898; >8Δ 84/101/218, 0.906. PacBio 15/9/13, 9/9/32, 21/8/1, 14/6/11, 7/5/21. Definitions correct: main sparsify run has min_unique 1 (identified rows all have n_unique>=1), λ8 g0, panel restriction applied. Known-recall denominator from eval_heldout.per_truth.tsv is 2,228 (ONT) / 4,402 (PacBio) known truths vs analyst's 2,232 / 4,406 (0.1-0.2%, immaterial). Reconciliation 145 = 131 + 3 + 11 consistent with my count (136 minus 5 single-exon = 131; analyst's step2 log for the chain match, not rerun).

DID NOT HOLD: (A) T3 denominator. The read-level trace has 14,589 'unique' reads for the 136 ONT candidates, but the builder's n_unique sums to 10,782; the 35% over-count sits in 12 candidates (e.g. L20581 ENST00000300557.3: 35 reported vs 1,935 traced; L10480: 831 vs 1,640; L22820: 19 vs 557). On the 124 candidates where n_unique is reproduced exactly (9,479 reads) the shares are: novel-ENSMUST 79.9% (report: 85.9%), junction error 7.4% (report: 5.2%, +42% relative), sibling overrun 8.1% (5.3%), annotated non-candidate 4.5% (3.5%). The per-candidate split 93/22/21 and the PacBio shares (344/347 reads reproduced) are unaffected, so recommendation 2's 1.3% / 5.5% / 1.2% decomposition stands. (B) Recommendation 3's key number ('-25/136 false at 0/2,004 true lost') is a one-sided ledger. step7_overhang.py only re-scores candidates that are already identified (lines 17-18), and the rule does not only remove unique reads, it creates them: previously unassignable overhang reads become compatible with exactly one candidate. In the analyst's own annend k=5 tables, 662/2,004 (33%) of true ONT identified candidates GAIN unique reads (3,808 gained vs 335 lost) and 21/136 depleted gain reads. Non-identified annotated candidates with own LRT>Δ and n_unique=0 - which become 'identified' the moment they gain one unique read - number 198 depleted (165 representative + 33 member), 247 unexpressed and 121 true on ONT (PacBio 22 / 4 / 271). The net effect on the depleted rate is therefore unmeasured and could be zero or adverse; the LRT change from re-chaining reads is also not modelled. The claim should be reported as 'removes 25 of the existing 136 calls' with the gain side explicitly unmeasured, not as a net -25 at 0 cost. (C) Minor: '8.4% -> ~6.6%' mixes the candidate count (112/1,721 = 6.5%) with the intron-chain-based rate (145/1,721); consistent arithmetic gives (145-24)/1,721 = 7.0%.

NOT DONE: the 5-read BAM spot check. The Bash tool failed with ENOSPC (harness output-capture temp dir full, likely the sibling agent's multi-GB intermediates under the shared scratchpad) after my second script and never recovered; only Read worked afterwards, so the read-level trace was checked against the analyst's own tables and logs, not against the BAM.

BOTTOM LINE: T1/T2/T5 and recommendations 1-2 are sound and reproduce to the read. T3's headline shares (86% / 5.2%) are computed on a denominator 35% larger than the builder's and shift beyond 10% relative on the consistent subset; recommendation 3's '0 cost' is a definitional gap (gain side of the rule never measured against the 198 + 247 zero-unique LRT>Δ depleted/unexpressed candidates). Refuted on those two points; the rest holds.

**Corrections.** T3 (ONT), restricted to the 124/136 candidates where n_unique is reproduced exactly (9,479 reads, vs 14,589 traced / 10,782 builder): novel-ENSMUST 79.9% (not 85.9%), junction errors 7.4% (not 5.2%), sibling overrun 8.1% (not 5.3%), annotated non-candidate 4.5% (not 3.5%). Summary sentence '86% of the 14,589 ONT unique reads' should read '~80% of the builder's 10,782 unique reads'. Recommendation 3 / T6: '-25/136 at 0/2,004 lost' is the removal side only; under annend k=5 the same rule adds unique reads to 662/2,004 true and 21/136 depleted identified candidates (3,808 reads gained vs 335 lost, ONT), and 198 depleted + 247 unexpressed (+121 true) non-identified annotated candidates on ONT (22 + 4 + 271 on PacBio) have LRT>Δ with n_unique=0 and would flip to 'identified' on a single gained read; net effect unmeasured. Known-recall denominators: 2,228 (ONT) / 4,402 (PacBio) per eval_heldout.per_truth.tsv, not 2,232 / 4,406 (immaterial). Depleted rate after min_unique>=2: (145-24)/1,721 = 7.0%, not ~6.6% (analyst mixed candidate count 112/1,721 with the intron-chain rate).

### rules-tradeoff

**Summary.** On ONT the current rule (lrt > Δ AND n_unique ≥ 1) reports 10.5% of depleted annotated candidates (136/1293; 7.9% of all 1,721 depleted targets in panel loci) and 11.5% of unexpressed-in-L1 candidates (172/1493) at candidate-level recall 0.870/0.877, and NO evidence rule reaches ≤5% on the raw depleted null (best: lrt > 8Δ & u ≥ 5 at 5.4% with recall 0.70) because 40% of the false passes (55/136) sit in loci where an expressed novel (ENSMUST) isoform is not among the fitted candidates and its reads are absorbed by the depleted sibling; on the "clean" depleted null (loci without such an unfitted novel, n=1050) lrt > 4Δ & u ≥ 1 reaches 4.8% at recall 0.827 (current: 7.7% / 0.870). On PacBio the current rule gives 5.7% depleted (24/423; 0.7% of 3,527 targets) at recall 0.926, and the Pareto-best rule at ≤5% is lrt > 8Δ with no unique-read requirement (3.8% at recall 0.964), or lrt > 8Δ & u ≥ 1 (1.65% at 0.922) if truncation decoys (20% pass under LRT-only) are to be controlled. The optimal rule is therefore NOT the same for both datasets: ONT needs the discrete-evidence requirement (u ≥ 1 alone dominates every LRT-only rule) plus a higher LRT multiplier, PacBio is best served by a stricter LRT alone; the only rule acceptable on both is lrt > 4–8Δ & u ≥ 1, at a cost of 4–10 ONT recall points. Decoys are far more benign than depleted isoforms (ONT 0.4% vs 10.5%; PacBio 3.3% vs 5.7%) because truncation decoys have zero unique reads by construction and skip/combo decoys are variants of an expressed, fitted source transcript, whereas depleted real isoforms are parents/siblings of unfitted expressed novels and differ from expressed siblings by features (small splice shifts, single exons) that ONT alignment errors reproduce; the false-pass rate under the current rule FALLS with the number of annotated candidates K (ONT: 74% at K=1, 16–23% at K=2, 7–9% at K=3–4, ≤7% at K≥5), so a per-locus multiplicity correction (EBIC log n_fitted changes ONT FP 10.5%→10.0%, PacBio 5.7%→5.2%) is neither warranted nor effective.

**Tables.**

All rates are per candidate (annotated candidates with ≥ 1 compatible read, λ=8, prior g0, held-out panel loci; over_cap rows = 0 in all panels). FP = fraction of null candidates passing the rule; recall = fraction of expressed annotated candidates passing. Truth-level denominators (expressed ENST truth in panel loci) are 1–2% larger for L1/decoy (ONT 3947 vs 3908 rows; PacBio 9707 vs 9383) and ~3–5% larger for sparsify (ONT 2371 vs 2304; PacBio 4547 vs 4342). Depleted targets in panel loci: ONT 1,721 (1,293 with a candidate row), PacBio 3,527 (423 with a row): on PacBio 88% of depleted isoforms never receive a compatible full-length read, so the all-target false-pass rate is 0.7% (current rule) vs 7.9% on ONT.

**Table 1 — ONT, false-pass rate vs recall by rule** (unexpr_L1 n=1493; recall_L1 n=3908; depleted n=1293; depleted_clean = depleted in loci without an unfitted expressed novel, n=1050; recall_SP n=2304; decoy all n=4458: skip 1482 / combo 395 / trunc5 1624 / trunc3 957; recall_DC n=4021)

| rule | unexpr_L1 | recall_L1 | depleted | depleted_clean | recall_SP | decoy_all | skip | combo | trunc5 | trunc3 | recall_DC |
|---|---|---|---|---|---|---|---|---|---|---|---|
| lrt>1Δ (LRT only) | 0.346 | 0.923 | 0.258 | 0.225 | 0.922 | 0.421 | 0.058 | 0.142 | 0.664 | 0.683 | 0.768 |
| lrt>2Δ | 0.293 | 0.902 | 0.212 | 0.177 | 0.902 | 0.365 | 0.047 | 0.104 | 0.587 | 0.587 | 0.748 |
| lrt>4Δ | 0.232 | 0.868 | 0.158 | 0.122 | 0.856 | 0.291 | 0.033 | 0.061 | 0.475 | 0.473 | 0.704 |
| lrt>8Δ | 0.172 | 0.801 | 0.118 | 0.082 | 0.795 | 0.211 | 0.022 | 0.041 | 0.352 | 0.337 | 0.640 |
| u>=1 | 0.119 | 0.889 | 0.120 | 0.089 | 0.883 | 0.0045 | 0.009 | 0.018 | 0 | 0 | 0.734 |
| u>=2 | 0.096 | 0.836 | 0.091 | 0.058 | 0.828 | 0.0027 | 0.005 | 0.010 | 0 | 0 | 0.669 |
| u>=3 | 0.087 | 0.791 | 0.078 | 0.047 | 0.780 | 0.0022 | 0.005 | 0.008 | 0 | 0 | 0.624 |
| u>=5 | 0.076 | 0.727 | 0.063 | 0.031 | 0.718 | 0.0020 | 0.005 | 0.005 | 0 | 0 | 0.559 |
| **lrt>1Δ & u>=1 (current)** | **0.115** | **0.877** | **0.105** | **0.077** | **0.870** | **0.0040** | 0.007 | 0.018 | 0 | 0 | 0.724 |
| lrt>1Δ & u>=2 | 0.095 | 0.830 | 0.087 | 0.056 | 0.821 | 0.0027 | 0.005 | 0.010 | 0 | 0 | 0.665 |
| lrt>2Δ & u>=1 | 0.112 | 0.863 | 0.094 | 0.066 | 0.858 | 0.0034 | 0.006 | 0.015 | 0 | 0 | 0.711 |
| lrt>4Δ & u>=1 | 0.103 | 0.838 | 0.077 | **0.048** | 0.827 | 0.0027 | 0.005 | 0.010 | 0 | 0 | 0.677 |
| lrt>4Δ & u>=2 | 0.092 | 0.813 | 0.073 | 0.044 | 0.801 | 0.0025 | 0.005 | 0.008 | 0 | 0 | 0.653 |
| lrt>8Δ & u>=1 | 0.084 | 0.781 | 0.065 | 0.035 | 0.775 | 0.0022 | 0.005 | 0.008 | 0 | 0 | 0.622 |
| lrt>8Δ & u>=2 | 0.080 | 0.769 | 0.063 | 0.033 | 0.763 | 0.0022 | 0.005 | 0.008 | 0 | 0 | 0.613 |
| lrt>8Δ & u>=5 | 0.074 | 0.708 | 0.054 | 0.024 | 0.698 | 0.0020 | 0.005 | 0.005 | 0 | 0 | 0.551 |
| lrt>Δ & frac>=0.01 | 0.114 | 0.834 | 0.094 | 0.067 | 0.838 | 0.0034 | 0.007 | 0.013 | 0 | 0 | 0.674 |
| lrt>Δ & frac>=0.05 | 0.092 | 0.707 | 0.068 | 0.038 | 0.724 | 0.0025 | 0.005 | 0.008 | 0 | 0 | 0.545 |
| lrt>Δ & frac>=0.10 | 0.084 | 0.632 | 0.055 | 0.026 | 0.648 | 0.0020 | 0.005 | 0.005 | 0 | 0 | 0.458 |
| EBIC: lrt>Δ+log(n_fitted) | 0.306 | 0.910 | 0.230 | 0.192 | 0.909 | 0.374 | 0.049 | 0.111 | 0.600 | 0.604 | 0.753 |
| EBIC & u>=1 | 0.113 | 0.869 | 0.100 | 0.071 | 0.863 | 0.0036 | 0.006 | 0.018 | 0 | 0 | 0.714 |
| EBIC & u>=2 | 0.095 | 0.827 | 0.086 | 0.055 | 0.820 | 0.0027 | 0.005 | 0.010 | 0 | 0 | 0.664 |
| lrt>Δ+log(K_annot) & u>=1 | 0.113 | 0.870 | 0.101 | — | 0.863 | 0.0036 | 0.006 | 0.018 | 0 | 0 | 0.715 |

**Table 2 — PacBio, false-pass rate vs recall by rule** (unexpr_L1 n=167; recall_L1 n=9383; depleted n=423; depleted_clean n=206; recall_SP n=4342; decoy all n=640: skip 76 / combo 209 / trunc5 341 / trunc3 14; recall_DC n=9924)

| rule | unexpr_L1 | recall_L1 | depleted | depleted_clean | recall_SP | decoy_all | skip | combo | trunc5 | trunc3 | recall_DC |
|---|---|---|---|---|---|---|---|---|---|---|---|
| lrt>1Δ (LRT only) | 0.138 | 0.989 | 0.109 | 0.121 | 0.989 | 0.308 | 0.105 | 0.110 | 0.478 | 0.214 | 0.988 |
| lrt>2Δ | 0.108 | 0.984 | 0.083 | 0.097 | 0.983 | 0.242 | 0.105 | 0.086 | 0.372 | 0.143 | 0.982 |
| lrt>4Δ | 0.084 | 0.974 | 0.062 | 0.078 | 0.974 | 0.181 | 0.079 | 0.067 | 0.276 | 0.143 | 0.974 |
| **lrt>8Δ** | 0.054 | 0.960 | **0.038** | 0.039 | **0.964** | 0.133 | 0.079 | 0.038 | 0.202 | 0.143 | 0.958 |
| u>=1 | 0.192 | 0.923 | 0.121 | 0.092 | 0.927 | 0.038 | 0.092 | 0.081 | 0 | 0 | 0.921 |
| u>=2 | 0.150 | 0.918 | 0.064 | 0.044 | 0.924 | 0.023 | 0.079 | 0.043 | 0 | 0 | 0.917 |
| u>=3 | 0.114 | 0.913 | 0.040 | 0.024 | 0.919 | 0.022 | 0.079 | 0.038 | 0 | 0 | 0.912 |
| u>=5 | 0.066 | 0.891 | 0.028 | 0.019 | 0.900 | 0.017 | 0.066 | 0.029 | 0 | 0 | 0.889 |
| **lrt>1Δ & u>=1 (current)** | **0.090** | **0.922** | **0.057** | **0.058** | **0.926** | **0.033** | 0.079 | 0.072 | 0 | 0 | 0.921 |
| lrt>1Δ & u>=2 | 0.078 | 0.918 | 0.036 | 0.034 | 0.923 | 0.019 | 0.066 | 0.034 | 0 | 0 | 0.917 |
| lrt>2Δ & u>=1 | 0.066 | 0.922 | 0.050 | 0.053 | 0.926 | 0.030 | 0.079 | 0.062 | 0 | 0 | 0.920 |
| lrt>4Δ & u>=1 | 0.060 | 0.920 | 0.033 | 0.039 | 0.924 | 0.022 | 0.066 | 0.043 | 0 | 0 | 0.919 |
| lrt>4Δ & u>=2 | 0.060 | 0.918 | 0.026 | 0.029 | 0.923 | 0.017 | 0.066 | 0.029 | 0 | 0 | 0.916 |
| lrt>8Δ & u>=1 | 0.048 | 0.916 | 0.017 | 0.010 | 0.922 | 0.017 | 0.066 | 0.029 | 0 | 0 | 0.913 |
| lrt>8Δ & u>=5 | 0.018 | 0.891 | 0.014 | 0.010 | 0.900 | 0.016 | 0.066 | 0.024 | 0 | 0 | 0.888 |
| lrt>Δ & frac>=0.05 | 0.090 | 0.921 | 0.052 | 0.053 | 0.925 | 0.033 | 0.079 | 0.072 | 0 | 0 | 0.920 |
| EBIC: lrt>Δ+log(n_fitted) | 0.120 | 0.985 | 0.097 | 0.117 | 0.986 | 0.266 | 0.105 | 0.096 | 0.411 | 0.143 | 0.984 |
| EBIC & u>=1 | 0.078 | 0.922 | 0.052 | 0.058 | 0.926 | 0.030 | 0.079 | 0.062 | 0 | 0 | 0.921 |
| EBIC & u>=2 | 0.066 | 0.918 | 0.033 | 0.034 | 0.923 | 0.019 | 0.066 | 0.034 | 0 | 0 | 0.917 |

**Table 3 — Pareto-optimal rules on the depleted null (FP on depleted vs recall on expressed non-depleted; raw null)**

| dataset | Pareto front, from strict to permissive (FP / recall) | best with FP ≤ 5% |
|---|---|---|
| ONT (raw depleted, n=1293 / 2304) | lrt>8Δ&u>=5 0.054/0.698 · u>=5 0.063/0.718 · lrt>8Δ&u>=2 0.063/0.763 · lrt>8Δ&u>=1 0.065/0.775 · lrt>4Δ&u>=2 0.073/0.801 · lrt>4Δ&u>=1 0.077/0.827 · u>=2 0.091/0.828 · lrt>2Δ&u>=1 0.094/0.858 · EBIC&u>=1 0.100/0.863 · current 0.105/0.870 · u>=1 0.120/0.883 · lrt>2Δ 0.212/0.902 · EBIC 0.230/0.909 · lrt>Δ 0.258/0.922 | none (min 5.4%) |
| ONT (clean depleted, n=1050 / 2304) | lrt>8Δ&u>=5 0.024/0.698 · u>=5 0.031/0.718 · lrt>8Δ&u>=2 0.033/0.763 · lrt>8Δ&u>=1 0.035/0.775 · lrt>4Δ&u>=2 0.044/0.801 · **lrt>4Δ&u>=1 0.048/0.827** · u>=2 0.058/0.828 · lrt>2Δ&u>=1 0.066/0.858 · current 0.077/0.870 · u>=1 0.089/0.883 | lrt>4Δ & u>=1 (4.8% / 0.827) |
| PacBio (raw depleted, n=423 / 4342) | lrt>8Δ&u>=5 0.014/0.900 · lrt>8Δ&u>=1 0.017/0.922 · lrt>4Δ&u>=2 0.026/0.923 · lrt>4Δ&u>=1 0.033/0.924 · **lrt>8Δ 0.038/0.964** · lrt>4Δ 0.062/0.974 · lrt>2Δ 0.083/0.983 · EBIC 0.097/0.986 · lrt>Δ 0.109/0.989 | lrt>8Δ (3.8% / 0.964); with u>=1 required: lrt>4Δ&u>=1 (3.3% / 0.924) |
| PacBio (clean depleted, n=206) | lrt>8Δ&u>=1 0.010/0.922 · lrt>4Δ&u>=2 0.029/0.923 · lrt>1Δ&u>=2 0.034/0.923 · lrt>8Δ 0.039/0.964 · lrt>4Δ 0.078/0.974 | lrt>8Δ (3.9% / 0.964) |

Same rule for both? No. ONT front is composed exclusively of rules with u ≥ 1 (u>=1 alone: 12.0%/0.883 dominates lrt>8Δ alone: 11.8%/0.795), PacBio front at ≤5% is LRT-only (lrt>8Δ) because positional evidence is informative there. The common rule lrt>4Δ & u>=1 gives ONT 7.7% (clean 4.8%)/0.827 and PacBio 3.3%/0.924; lrt>8Δ & u>=1 gives ONT 6.5% (3.5%)/0.775 and PacBio 1.7%/0.922.

**Table 4 — false-pass rate of the current rule by K = number of annotated candidates (with ≥ 1 compatible read) in the locus** (cells: pass rate, n)

| K | ONT unexpr_L1 | ONT depleted | ONT decoy | ONT recall (true_L1) | PacBio unexpr_L1 | PacBio depleted | PacBio decoy | PacBio recall (true_L1) |
|---|---|---|---|---|---|---|---|---|
| 1 | 0.742 (89) | 0.750 (28) | — (0) | 0.992 (618) | 0.182 (22) | 0.105 (19) | 1.0 (1) | 0.987 (541) |
| 2 | 0.164 (159) | 0.226 (164) | 0.024 (85) | 0.934 (831) | 0.154 (39) | 0.094 (85) | 0.052 (58) | 0.948 (1707) |
| 3–4 | 0.073 (548) | 0.092 (545) | 0.002 (1345) | 0.864 (1408) | 0.043 (47) | 0.078 (167) | 0.032 (251) | 0.915 (3700) |
| 5–8 | 0.074 (487) | 0.050 (437) | 0.004 (2290) | 0.782 (859) | 0.077 (39) | 0.008 (128) | 0.023 (262) | 0.907 (2681) |
| ≥9 | 0.019 (210) | 0.050 (119) | 0.004 (738) | 0.776 (192) | 0.000 (20) | 0.000 (24) | 0.044 (68) | 0.908 (754) |

With lrt>8Δ & u>=1 (ONT): unexpr 0.70 / 0.13 / 0.04 / 0.04 / 0.005; depleted 0.71 / 0.17 / 0.04 / 0.03 / 0.008 — the K=1–2 excess is unaffected by the LRT threshold. ONT depleted K=1: 27 of 28 candidates are in loci with an unfitted expressed novel isoform.

**Table 5 — why depleted ≠ decoy: decomposition of the null under the current rule**

(a) Loci with an expressed novel (ENSMUST) truth whose path is not a fitted candidate (not in graph or not selected; ONT: only 1,992/6,224 in-locus novel truths are in the graph):

| dataset / null | n (no unfitted novel) | FP | n (unfitted novel in locus) | FP | share of false passes in such loci |
|---|---|---|---|---|---|
| ONT unexpressed-L1 | 1120 | 0.096 | 373 | 0.174 | 65/172 = 38% |
| ONT depleted | 1050 | 0.077 | 243 | 0.226 | 55/136 = 40% |
| ONT decoy | 4000 | 0.004 | 458 | 0.009 | 4/18 |
| PacBio depleted | 206 | 0.058 | 217 | 0.055 | 12/24 |
| PacBio decoy | 438 | 0.030 | 202 | 0.040 | 8/21 |

(b) Distinguishing structure of the null candidate relative to all other fitted candidates in the locus (ONT sparsify/decoy runs; pass rate of current rule, n):

| structure class | ONT depleted | ONT unexpressed | ONT expressed (recall) | ONT decoy |
|---|---|---|---|---|
| all private introns are small splice shifts (≤15 bp) | 0.250 (56) | 0.352 (54) | 0.868 (76) | skip: 0.667 (3) |
| private intron with no shared end (novel exon/skip-like) | 0.236 (148) | 0.207 (150) | 0.947 (628) | combo: 0.000 (18) |
| private intron sharing one end, shift >15 bp (exon skip type) | 0.054 (609) | 0.030 (595) | 0.900 (897) | skip: 0.006 (1442); combo 0.000 (27) |
| no private intron (ends / intron combination only) | 0.097 (453) | 0.073 (287) | 0.726 (587) | combo 0.020 (345); trunc5 0.000 (1624); trunc3 0.000 (957) |
| single exon | 0.333 (15) | 0.633 (60) | 0.934 (91) | — |

Trunc5/trunc3 decoys have n_unique = 0 by construction (contained in their expressed source) and are only exposed to LRT-only rules (ONT 66%/68%, PacBio 48%/21% pass at lrt>Δ; 35%/34% and 20%/14% at lrt>8Δ). False passes are not marginal calls: median n_unique among ONT depleted false passes = 6 (IQR 2–45), median LRT 41 nats; ONT unexpressed-L1 false passes median n_unique 12, LRT 89 nats.

**Table 6 — expected effect of the recommended change (counts, held-out panels, λ8 g0)**

| dataset | rule | depleted false passes | of all depleted targets | expressed non-depleted calls (recall) | unexpressed-L1 false passes | expressed-L1 calls |
|---|---|---|---|---|---|---|
| ONT | current lrt>Δ & u>=1 | 136/1293 (10.5%) | 7.9% of 1721 | 2004/2304 (0.870) | 172/1493 (11.5%) | 3426/3908 (0.877) |
| ONT | lrt>4Δ & u>=1 | 99/1293 (7.7%; clean 4.8%) | 5.8% | 1906/2304 (0.827) | 153/1493 (10.3%) | 3274/3908 (0.838) |
| ONT | lrt>8Δ & u>=1 | 84/1293 (6.5%; clean 3.5%) | 4.9% | 1786/2304 (0.775) | 126/1493 (8.4%) | 3053/3908 (0.781) |
| PacBio | current lrt>Δ & u>=1 | 24/423 (5.7%) | 0.7% of 3527 | 4022/4342 (0.926) | 15/167 (9.0%) | 8655/9383 (0.922) |
| PacBio | lrt>8Δ (no u) | 16/423 (3.8%) | 0.45% | 4184/4342 (0.964) | 9/167 (5.4%) | 9003/9383 (0.960) |
| PacBio | lrt>8Δ & u>=1 | 7/423 (1.7%) | 0.2% | 4001/4342 (0.922) | 8/167 (4.8%) | 8592/9383 (0.916) |

**Method.** Scripts (all under /tmp/claude-13757/-scratch1-txp-discovery-recomb2027/5f8fb204-5ef1-4e7e-b51b-6401e9329b55/scratchpad/analystB/): load.py reads the six solve.identify.tsv files (main layer_L1nomin ONT/PacBio; controls/sparsify; controls/decoy), keeps λ=8 prior=g0, computes per locus n_fitted (= identify rows with excluded==False, all candidates incl. novel) and K_annot (= annotated candidate rows), restricts to the run's own eval/panel_heldout.tsv loci and annotated_id != '.', and labels candidates: L1nomin true = in expressed_ids.txt, unexpressed = otherwise; sparsify depleted = in targets.txt, true = expressed minus targets; decoy = id starts with DECOY (kind from data/refs/decoy_ids.tsv), true = expressed. Pickles {ds}_{src}.pkl. rules.py evaluates 39 rules on every set (lrt > kΔ for k in 1,2,4,8; n_unique >= u for u in 1,2,3,5; all (k,u) combinations; n_unique/n_compatible >= f for f in 0.01,0.05,0.1 alone and with lrt > Δ; EBIC lrt > Δ + log(n_fitted) alone and with u; lrt > Δ + log(K_annot)), writes rule_rates.tsv and Pareto fronts (rule not dominated in (FP, recall)). kbins.py bins K_annot into 1,2,3-4,5-8,>=9 and reports pass rates of the current rule, lrt>8Δ&u>=1 and LRT-only per class (kbins.tsv). nullstruct.py re-reads the sparsify/decoy identify files with the exons column, derives intron sets, and classifies each annotated candidate's private introns relative to the union of introns of all other fitted candidates in its locus (small shift <=15 bp sharing one end / shift >15 / no shared end / no private intron / single exon); it also flags loci with an expressed ENSMUST truth (from each run's oracle/truthcheck.tsv, in_locus == true) whose segment path is not among the fitted candidate paths (string match on the path column). final.py adds that flag to all six sets (for L1nomin it re-reads the paths), reports truth-level denominators from truthcheck, splits every null by the flag, and recomputes the rule table on the clean depleted null and on K>=2 (rule_rates_clean.tsv). pareto_clean.py converts to all-target denominators (n_targets from eval/depleted_rates.tsv: ONT 1721, PacBio 3527) and Pareto fronts on the clean null. Sanity checks: in the sparsify run (min_unique 1) the tier-based 'passes the LRT' set equals lrt>Δ except 101 ONT / 2 PacBio rows with lrt>Δ, n_unique==0 that were absorbed into multi-member families (tier member); all identified rows satisfy lrt>Δ & n_unique>=1 and vice versa, so the lrt column was used directly for all rules. No (locus, annotated_id) duplicates; no over_cap rows in any panel.

**Recommendation.** 1. Keep the discrete-evidence requirement (n_unique >= 1) as a hard part of the identification rule on ONT; it is the single most effective component (u>=1 alone: ONT depleted 12.0% / recall 0.883 vs LRT-only 25.8% / 0.922, and 0.45% on decoys) and every Pareto-optimal ONT rule contains it. Fraction-based rules (n_unique/n_compatible) are dominated by (k,u) rules on both datasets and should not be adopted. 2. Raise the LRT multiplier and make it a dataset-calibrated parameter (k·Δ): on ONT use lrt > 4Δ & u>=1 — depleted false passes 136 -> 99 of 1293 (10.5% -> 7.7%; on the clean null 7.7% -> 4.8%, i.e. the 5% target on the part of the null the evidence rule can control), unexpressed-L1 172 -> 153 of 1493, at a cost of 98 expressed calls (recall 0.870 -> 0.827 on sparsify, 0.877 -> 0.838 on L1). lrt > 8Δ & u>=1 reaches 6.5% (clean 3.5%) at a further 120 lost calls (0.775) and is only worth it if the depleted rate must be pushed below 5% on all targets (4.9% of 1721). 3. On PacBio the best rule at FP <= 5% on the depleted null is lrt > 8Δ WITHOUT the unique-read requirement (3.8%, recall 0.964, +162 expressed calls and -8 depleted calls vs current 5.7%/0.926), confirming that positional support is admissible on PacBio; but this rule passes 20% of trunc5 decoys and 13% of all decoys, so if the decoy control is to be reported as a headline number use lrt > 8Δ & u>=1 (depleted 1.7%, decoy 1.7%, recall 0.922, -21 expressed calls vs current) or lrt > 4Δ & u>=1 (3.3% / 0.924). The rule is therefore not the same for both datasets: recommend exposing k as --lrt-mult with defaults k=4 on ONT-like data (calibrated on the depleted control, clean null) and k=8 on PacBio-like data, with --min-unique 1 on ONT and the positional-admissibility switch calibrated on truncation decoys (as already planned). 4. Do NOT add a per-locus multiplicity correction: EBIC-style Δ' = Δ + log(n_fitted) changes the current rule's ONT depleted rate 10.5% -> 10.0% and PacBio 5.7% -> 5.2% (recall -0.7 / 0 points) because Δ = ½ log N ≈ 3-4 nats and log(n_fitted) ≈ 1-2 nats, while false passes have median LRT 41-89 nats; and the false-pass rate falls with K (ONT 74% at K=1, 16-23% at K=2, <= 9% at K>=3), the opposite of a multiple-testing signature. 5. The residual ONT excess is a candidate-generation problem: 40% of depleted false passes (55/136) and 27/28 K=1 depleted false passes are annotated candidates absorbing the reads of an expressed novel isoform that is not among the fitted candidates (novel truth in graph only 32% on ONT). The effective remedy is upstream (getting more novel truth paths into the graph / fitted set) or a flag on identified annotated candidates in K<=2 loci whose unique reads are chain-compatible with no fitted alternative; no LRT/unique threshold removes these (at lrt>8Δ&u>=1 the K=1 and K=2 depleted rates are still 71% and 17%). 6. For the controls section, report the depleted (sparsification) null as the stringent null and the decoy null as a control for positional-only support only: trunc decoys have zero unique reads by construction (0% under any u>=1 rule; 66%/48% under LRT-only on ONT/PacBio) and skip/combo decoys are variants of an expressed, fitted source transcript, which explains their 0.4% (ONT) / 3.3% (PacBio) pass rate versus 10.5% / 5.7% for depleted real isoforms.

**Caveats.** (1) All rates are per annotated candidate with >= 1 compatible read, at λ=8 prior g0, on each run's own held-out panel (the sparsify and decoy panels differ from the main panel; ONT sparsify panel loci are fewer). Per-target rates for depleted isoforms are given in Table 6 (ONT 7.9% of 1721; PacBio 0.7% of 3527) — on PacBio 88% of depleted isoforms never receive a compatible read, so its candidate-level rates rest on small n (423 depleted, 167 unexpressed-L1, 76 skip decoys) and differences of < 2 points between rules are within noise (e.g., 24 vs 16 false passes). (2) Rule pass rates are computed from the recorded lrt/delta/n_unique columns; refitting on the reported set, family formation and the containment/end-confirmation logic are not re-run, so the -id GTF produced by a changed rule may differ slightly (e.g., eval/depleted_rates.tsv counts 145 depleted reported by -id on ONT via intron-chain matching vs 136 identified candidate rows here). (3) 'Clean' depleted null = loci without an expressed ENSMUST truth whose path string is absent from the fitted candidates; path matching is exact on the truthcheck path column, and novel truths that are absent from the graph (in_graph false) count as unfitted; the split is diagnostic, the raw rates remain the honest control numbers. (4) The unexpressed-in-L1 null is itself contaminated by parents of expressed novel isoforms (25% of its ONT candidates are in loci with an unfitted novel), which is why it is as stringent as the depleted null. (5) The structural classification (Table 5b) uses a 15 bp threshold for 'small shift' and compares against all fitted candidates in the locus (annotated + selected novel), not against the annotation alone. (6) Recall denominators are candidate rows (expressed annotated with >= 1 compatible read); truth-level recall is 1-5% lower (Table header; e.g., ONT sparsify 0.870 candidate-level = 0.845 truth-level of 2371). (7) Decoy calibration numbers here differ slightly from eval/decoy_calibration.tsv because that script also excludes over_cap (none in panel) and reports by unique-read bin rather than by rule. (8) No BAMs were used; the origin of the unique reads of depleted candidates in loci without an unfitted novel (presumed alignment errors of sibling reads, consistent with the elevated rate for small splice shifts and single-exon candidates) was not verified read by read.

**Skeptic verdict (refuted=False).** Re-derived independently (own pandas code on the six solve.identify.tsv files, lambda=8 prior=g0, each run's own eval/panel_heldout.tsv, annotated_id != '.', K = annotated candidate rows per locus; scripts in scratchpad/reviewerB/). Definitions match CONTEXT: the unexpressed null and L1 recall come from layer_L1nomin (the min_unique 0 run; 526 ONT / 635 PacBio identified rows there have n_unique=0, confirming it is the nomin run), depleted = targets.txt ids, recall = expressed_ids minus targets, decoys = DECOY* with kinds from decoy_ids.tsv; over_cap = 0 and no (locus, id) duplicates in any panel; in the min_unique-1 runs tier=='identified' equals exactly lrt>delta & n_unique>=1 (0 mismatches either way). Every consequential number held exactly: ONT depleted current rule 136/1293 = 0.105, recall 2004/2304 = 0.870; lrt>4d&u>=1 99/1293 = 0.077, 1906/2304 = 0.827; lrt>8d&u>=1 84/1293 = 0.065, 0.775; lrt>8d&u>=5 70/1293 = 0.054; u>=1 alone 155/1293 = 0.120 / 0.883; LRT-only 334/1293 = 0.258 / 0.922; EBIC&u>=1 129/1293 = 0.100. ONT unexpressed-L1 172/1493 = 0.115 at 3426/3908 = 0.877. ONT decoys 18/4458 = 0.004 (trunc5/trunc3 0 under any u>=1 rule; 0.664/0.683 at lrt>d, 0.352/0.336 at 8d). PacBio depleted 24/423 = 0.057 / 4022/4342 = 0.926; lrt>8d alone 16/423 = 0.038 / 0.964; lrt>8d&u>=1 7/423 = 0.017 / 0.921; lrt>4d&u>=1 14/423 = 0.033 / 0.924; PacBio decoys 21/640 = 0.033, trunc5 0.202 at lrt>8d. Table 4 K-bins reproduce cell for cell (ONT depleted 0.750(28)/0.226(164)/0.092(545)/0.050(437)/0.050(119); PacBio 0.105(19)/0.094(85)/0.078(167)/0.008(128)/0.000(24)). Clean-null split reproduces: ONT depleted 1050 clean (81 FP, 0.077) vs 243 in loci with an unfitted expressed ENSMUST truth (55 FP, 0.226), 55/136; clean lrt>4d&u>=1 = 0.048; L1 unexpressed 1120/373, 65/172; K=1 depleted 27/28 in unfitted-novel loci; in-graph novel truths 1992/6224 (L1) and 2018/6220 (sparsify). Per-target: 136/1721 = 7.9%, 24/3527 = 0.7%; eval/depleted_rates.tsv -id gives 145/1721 = 0.084 and 75/3527 = 0.021, a 6.6% discrepancy the analyst discloses (GTF matching vs candidate rows). Read spot check (5 reads): depleted ONT false pass ENST00000358572.10 in clean K=3 locus L34693 has n_unique=5; exactly 5 reads end past its private 3' extension (no read carries its private intron within +-30 bp); read_to_isoform sources: 3 from novel isoforms ENSMUST00000039540.12 / ENSMUST00000110255.8 of the antisense neighbour locus L35821 (mis-spliced across the locus boundary) and 2 from the expressed fitted sibling ENST00000508268.1 with a spurious downstream splice; none from the depleted isoform (control intact). This supports the analyst's mechanism (unique reads are alignment-error reads from other transcripts) and shows the locus-level 'clean' flag misses cross-locus novel spill-over, so 55/136 is a lower bound on the novel-absorption share. What did not fully hold: (1) 'NO evidence rule reaches <=5% on the raw depleted null' is limited to the analyst's 39-rule grid; rules outside it do: lrt>16d&u>=1 0.051 / recall 0.708 (slightly dominates the quoted lrt>8d&u>=5 0.054 / 0.698), u>=10 0.047 / 0.602, lrt>32d&u>=1 0.038 / 0.605, frac>=0.2 0.047 / 0.561; the substantive point (nothing reaches 5% raw above recall ~0.71) stands. (2) 'u>=1 alone dominates every LRT-only rule' is not literally true: lrt>8d alone has FP 0.118 < 0.120 for u>=1; lrt>8d is dominated by lrt>4d&u>=1 instead, and the ONT raw front the analyst lists itself contains LRT-only rules at its high-recall end (lrt>2d, EBIC, lrt>d), contradicting 'composed exclusively of rules with u>=1'. (3) The headline 'the optimal rule is NOT the same for both datasets' rests on PacBio counts of 24 vs 16 vs 7 events out of 423 (95% CI of 5.7% is roughly 3.7-8.3%, so 3.8% for lrt>8d-only is not separable from current); the analyst's own common rule lrt>4d&u>=1 gives PacBio 0.033 / 0.924, i.e. only 11 fewer expressed calls than current (4011 vs 4022) while cutting depleted passes from 24 to 14, and the lrt>8d-only PacBio pick contradicts the project's standing decoy-calibration decision that positional-only support is never a call (trunc5 decoys 20% at 8d, reproduced). A common rule is therefore defensible at negligible PacBio cost; the analyst does state this alternative but buries it. None of these is a >10% numeric error or a wrong definition, so the recommendation is not refuted.

**Corrections.** (a) Replace 'no evidence rule reaches <=5% on the raw ONT depleted null (best lrt>8d&u>=5 at 5.4%/0.698)' with: no rule reaches 5% at recall above ~0.71; outside the tested grid lrt>16d&u>=1 gives 5.1%/0.708 (dominates lrt>8d&u>=5), u>=10 4.7%/0.602, lrt>32d&u>=1 3.8%/0.605. (b) 'u>=1 alone dominates every LRT-only rule' -> lrt>8d alone has FP 0.118 vs 0.120 for u>=1; correct statement: every LRT-only rule with FP < 0.2 is dominated by some (k,u>=1) rule (lrt>8d by lrt>4d&u>=1: 0.077/0.827 vs 0.118/0.795); 'ONT front composed exclusively of u>=1 rules' holds only below FP ~0.12 (the listed front includes lrt>2d, EBIC, lrt>d). (c) PacBio rule differences (24 vs 16 vs 7 of 423) are within binomial noise for the current-vs-lrt>8d-only comparison; lrt>4d&u>=1 costs 11 of 4342 expressed calls (0.926->0.924) on PacBio, so a single common rule lrt>4d&u>=1 (ONT 7.7%/0.827 raw, 4.8% clean; PacBio 3.3%/0.924) is consistent with all the data and with the project's decoy-calibration decision, whereas lrt>8d-only on PacBio passes 20% of trunc5 decoys. (d) The locus-level 'unfitted novel' flag misses reads spilling over from novel isoforms of neighbouring loci (spot check: 3 of 5 unique reads of a 'clean' false pass came from ENSMUST isoforms of the adjacent antisense locus), so 55/136 (40%) is a lower bound on the novel-absorption share and the 'clean' 4.8% is not a pure alignment-error null. (e) Minor: the sparsify truthcheck gives 2018/6220 in-graph novel truths, the L1 run 1992/6224; both are ~32%.

### pacbio-contained-novel

**Summary.** On the PacBio held-out panel the containment rule removed 1,365 novel-chain candidates (754 TRUE by intron chain, 611 FALSE), but 771 of them duplicate a chain that -rep already calls; the decision set that matters for recall is the 594 whose chain is not called (83 TRUE covering 51 unrecovered truths = the report's 47-48 losses, 511 FALSE), and every one of them has n_unique = 0, so discrete evidence cannot help. The best separating statistics are properties of the internal end (the end that differs from the container), not of the fit: distance of that end from the container's end (AUC 0.89; FALSE median 65 bp, TRUE 265 bp), its pile-up ratio n/expected (AUC 0.87; FALSE median 1.0, TRUE 32; the calibrated ratio* = 2,804 is meaningless), and coincidence with a container splice site (490/510 FALSE start within 10 bp of an internal acceptor vs 32/82 TRUE): the FALSE fragments are reads that lost a short first exon to 5' truncation and pile up at the exon-2 acceptor (plus 5-9 bp of intronic extension or a <10 bp soft clip that the builder's clipped-exon test does not catch), and the positional LRT (AUC 0.74) is only useful in its far tail. Rule "internal ratio > 3 AND internal end >= 100 bp inside the container" re-admits 56 TP / 31 FP and 37 truths: novel recall 0.875 -> 0.899 at unchanged novel-call precision (0.621 -> 0.622), F1 0.9423 -> 0.9431; adding the splice-site exclusion (>10 bp from any container splice site) gives 36 TP / 6 FP (+24 truths, precision 0.625, F1 0.9433), and adding "lrt > 100 delta OR the ratio rule" with a container-not-annotated condition reaches 65 TP / 8 FP, +47 truths (novel recall 0.905 = search level, precision 0.629, F1 0.9443). On ONT the same rules are neutral-to-harmful: the 468 excluded uncalled-chain candidates contain only 3 TRUE (2 truths), a fixed ratio > 3 admits 19-37 FP and 0 TP (F1 -0.002 to -0.004), whereas ONT's calibrated threshold (6.9) with the distance condition admits 0/0, so the threshold must stay calibrated on ONT and only PacBio's degenerate calibration needs the fixed floor.

**Tables.**

**Table 1. Decomposition of contained novel end-variants (lambda 8, g0, held-out panel loci; label = intron chain equals an expressed truth chain)**

| set | PacBio | ONT |
|---|---|---|
| S: novel-path candidates with >= 1 novel end, contained in another fitted candidate, multi-exon | 3,540 | 737 |
| of which intron chain already annotated (end-variants of known chains; TRUE) | 1,891 (1,883 TRUE) | 237 (227 TRUE) |
| novel-chain S | 1,649 (932 TRUE / 717 FALSE) | 500 (15 / 485) |
| D = novel-chain S actually excluded in layer_L1 | 1,365 (754 / 611) | 488 (13 / 475) |
| D_dup: chain already called in L1 -rep (container has the same chain + 1 adjacent segment) | 771 (671 / 100) | 20 (10 / 10) |
| D_new: chain not called in L1 -rep (decision set) | 594 (83 / 511) | 468 (3 / 465) |
| distinct unrecovered novel truths reachable from D_new | 51 (48 distinct chains; 46 = noconfirm -rep gain) | 2 |
| n_unique among D | 0 for all 1,365 | 0 for all |
| TRUE with annotated container | 0 / 754 (containers match ENSMUST truths in 81/83 recoverable) | 0 / 13 |
| FALSE with annotated container | 415 / 611 | 463 / 475 |
| D_new blocked only by a novel end shared with the container (no internal novel end) | 2 | 20 (all dups) |

**Table 2. Statistics on the PacBio decision set D_new (82 TRUE / 510 FALSE with an internal novel end; AUC for TRUE > FALSE)**

| statistic | AUC | TRUE median (q10-q90) | FALSE median (q10-q90) |
|---|---|---|---|
| distance of internal end from container end (bp) | 0.892 | 265 (85-621) | 65 (38-153) |
| internal-end n / max(expected, 1) | 0.871 | 27.6 | 1.01 |
| internal-end ratio n/expected (ends.tsv) | 0.865 | 32.2 (1.6-1,190) | 1.01 (0.62-12.5) |
| n / max(expected, 0.01 N_locus) | 0.858 | 7.5 | 1.01 |
| internal end within 10 bp of a container splice site | 0.785 (as distance) | 32/82 (39%) | 490/510 (96%) |
| lrt / delta (noconfirm fit) | 0.740 | 113 (10.8-811) | 18.9 (9.6-65) |
| n_compatible | 0.740 | 248 | 110 |
| container n_compatible | 0.716 | 814 | 416 |
| internal-end pile-up n | 0.630 | 172 | 112 |
| theta | 0.624 | 0.125 | 0.085 |
| frac of container's compatible reads | 0.547 | 0.32 | 0.28 |
| fraction of reads at the end with >= 10 bp soft clip | 0.208 (lower = TRUE) | 0.01 | 0.22 |
| n_unique | 0.500 | 0 | 0 |
| expected (kernel truncation mass) | 0.207 | 3.5 | 93 |

**Table 3. Rules on PacBio (TP/FP = D_new candidates admitted; truths = distinct newly recovered novel truths; implied panel metrics from L1 -rep baseline: 2,496 novel calls, 1,550 TP, 1,348/1,541 novel truths, overall 14,149 preds / 13,179 TP / 10,543 of 11,057 truths). "current" = every novel end incl. those shared with the container must pass; "internal" = only the end that differs is tested.**

| rule | TP | FP | truths | novel prec | novel recall | F1 |
|---|---|---|---|---|---|---|
| L1 -rep (rule as is, ratio* = 2,804) | 0 | 0 | 0 | 0.6210 | 0.8748 | 0.9423 |
| no containment rule (noconfirm) | 83 | 511 | 51 | 0.5285 | 0.9079 | 0.9279 |
| current: ratio > 2 / 5 / 10 / 50 / 1000 | 71/59/48/33/12 | 112/70/54/33/7 | 44/36/29/20/7 | 0.605/0.613/0.615/0.618/0.621 | 0.903/0.898/0.894/0.888/0.879 | 0.9407/0.9417/0.9419/0.9422/0.9425 |
| internal ratio > 3 / 5 / 10 | 65/61/51 | 93/71/55 | 41/38/32 | 0.609/0.613/0.615 | 0.901/0.899/0.896 | 0.9412/0.9418/0.9420 |
| internal n >= 5 / 20 / 50 / 100 | 83/82/76/63 | 511/495/408/275 | 51/50/47/43 | 0.529/0.531/0.546/0.569 | 0.908/0.907/0.905/0.903 | 0.928/0.928/0.931/0.935 |
| n/max(expected, 0.01 N) > 5 / 10 / 20 | 56/37/25 | 69/35/17 | 37/25/18 | 0.613/0.618/0.621 | 0.899/0.891/0.886 | 0.9418/0.9424/0.9426 |
| n/max(expected, 1) > 5 / 20 / 50 | 61/44/32 | 70/38/25 | 38/27/21 | 0.613/0.618/0.620 | 0.899/0.892/0.888 | 0.9418/0.9424/0.9425 |
| lrt > 5 / 20 / 50 / 100 delta | 83/62/52/43 | 511/240/72/28 | 51/51/50/44 | 0.529/0.576/0.612/0.621 | 0.908/0.908/0.907/0.903 | 0.928/0.937/0.9423/0.9435 |
| internal end >= 100 / 150 / 300 bp inside container | 68/63/36 | 69/52/29 | 44/41/27 | 0.615/0.618/0.619 | 0.903/0.901/0.892 | 0.9421/0.9426/0.9427 |
| **B: internal ratio > 3 AND dist >= 100** | 56 | 31 | 37 | 0.6218 | 0.8988 | 0.9431 |
| E: internal end > 10 bp from any container splice site | 51 | 21 | 37 | 0.6234 | 0.8988 | 0.9434 |
| **G: E AND B** | 36 | 6 | 24 | 0.6249 | 0.8903 | 0.9433 |
| J: E AND (B OR lrt > 100 delta) | 39 | 6 | 28 | 0.6253 | 0.8929 | 0.9435 |
| B AND container not annotated | 56 | 7 | 37 | 0.6276 | 0.8988 | 0.9439 |
| lrt > 100 delta AND container not annotated | 43 | 3 | 44 | 0.6267 | 0.9033 | 0.9443 |
| (B OR lrt > 100 delta) AND container not annotated | 65 | 8 | 47 | 0.6286 | 0.9053 | 0.9443 |

Known-chain end-variants (1,884 excluded, 1,879 TRUE) admitted by the same rules: B 9, G 1, J 1 (no flood of duplicate known calls). D_dup admissions under B: 57 TRUE / 13 FALSE duplicates (per-prediction TPs/FPs, no recall) unless chain-level dedup is applied.

**Table 4. Same rules on ONT (D_new = 468: 3 TRUE / 465 FALSE, 2 reachable truths; baseline 445 novel calls at 0.400, novel recall 0.533, F1 0.8669)**

| rule | TP | FP | truths | novel prec | F1 |
|---|---|---|---|---|---|
| no containment rule | 3 | 465 | 2 | 0.198 | 0.8225 |
| current: ratio > 2 / 5 / 10 | 0/0/0 | 72/7/0 | 0 | 0.344/0.394/0.400 | 0.8597/0.8662/0.8669 |
| internal ratio > 3 / 5 / 10 | 0/0/0 | 37/9/1 | 0 | 0.369/0.392/0.399 | 0.8632/0.8660/0.8668 |
| internal n >= 20 / 100 | 3/3 | 230/104 | 2 | 0.267/0.328 | 0.8445/0.8568 |
| lrt > 50 / 100 delta | 1/1 | 120/50 | 1 | 0.316/0.361 | 0.8550/0.8620 |
| dist >= 100 | 2 | 395 | 2 | 0.214 | 0.8289 |
| B: ratio > 3 AND dist >= 100 | 0 | 32 | 0 | 0.373 | 0.8637 |
| B with ONT-calibrated ratio* = 6.9 | 0 | 0 | 0 | 0.400 | 0.8669 |
| E (> 10 bp from container splice site) | 0 | 228 | 0 | 0.265 | 0.8444 |
| G: E AND B | 0 | 19 | 0 | 0.384 | 0.8650 |
| G with clip fraction < 0.5, or G AND container not annotated | 0 | 0 | 0 | 0.400 | 0.8669 |
| lrt > 100 delta AND container not annotated | 1 | 0 | 1 | 0.401 | 0.8670 |

**Method.** All scripts and intermediates are under /tmp/claude-13757/-scratch1-txp-discovery-recomb2027/5f8fb204-5ef1-4e7e-b51b-6401e9329b55/scratchpad/analystC/ (no project file modified). features.py <ds>: loads solve.identify.tsv (lambda 8, prior g0, panel loci) from layer_L1noconfirm, builds S = novel (annotated_id '.') multi-exon candidates with novel_ends > 0 whose path is a contiguous sub-array of another listed candidate's path (strictly increasing ids, so position of the first id decides), picks the container with most compatible reads, and computes per candidate: fit stats (lrt, delta, theta, n_compatible, n_unique), graph-derived novel_start/novel_end (source/sink annotated flags in loci.jsonl), 5'/3' distance from the container's ends (sum of container segment lengths before/after), read-class evidence (reads with at_start/at_end at the candidate's first/last segment; reads compatible with the container starting/ending internally), the ends.tsv join by (locus, seg, is_start), the L1 run's excluded flag/tier for the same (locus, path), and the label = intron set of the exons column equals the intron set of an expressed truth transcript (truth_expressed.gtf, same chrom/strand, transcript inside the panel locus); known_chain = intron set present in baselines/annotation.gtf. Outputs S_<ds>.tsv, truth_<ds>.tsv. explore.py / rules.py: define D = novel-chain candidates excluded in layer_L1; chain_called_L1rep = the chain is emitted by an identified/representative L1 candidate in the locus (D_new = not called); internal-end statistics = stats of the novel end that differs from the container (the weaker of two if both differ; candidates whose only novel end is shared with the container are admitted automatically under 'internal' semantics), floored ratios, AUCs by rank statistic, and rule evaluation with implied panel metrics = L1 -rep summary.tsv counts plus admitted D_new TP/FP and distinct newly recovered ENSMUST truths (per_truth recovered_ic of oracle-lambda8.g0-rep) (rules_<ds>.tsv). final_rules.py / final_eval.py add the container-not-annotated condition, the container's truth identity, the splice-site distance (candidate's internal-end exon boundary vs container acceptors/donors), and soft-clip statistics from clipstat.py (pysam on the original PacBio/ONT BAMs: reads whose 5'/3' aligned end is within 60 bp of the internal end; fraction with >= 10 bp soft clip on that side) -> D_<ds>.clip.tsv, final_eval_<ds>.tsv. read_origin.py maps reads at the internal ends of FALSE-passing PacBio fragments to their source isoform (PacBio.simulated.read_to_isoform.tsv.gz) and read/transcript lengths. Sanity checks: panel truth 11,057 multi-exon / 1,545 ENSMUST matches eval; the 83 recoverable candidates cover 48 chains of which 46 are exactly the noconfirm -rep gains and 1 is unrecovered by every run, matching the report's 47/48.

**Recommendation.** 1. Replace the degenerate confirmation threshold on PacBio and test only the end that differs from the container. In solve_loci.rs the containment test (`!annotated && unconf > 0 && containers non-empty`) counts a novel end shared with the container as unconfirmed; count only internal novel ends (9 candidates here, harmless but wrong). For the internal end use ratio_star = q95 of the single-isoform calibration only when that calibration is non-degenerate (q95 <= ~10, as on ONT where it is 6.9); when the kernel predicts ~0 reads at interior peaks (PacBio q95 = 2,804) fall back to a fixed floor of 3, and additionally require the internal end to lie >= 100 bp (about 1.3 x scale5 = 78 bp) inside the container's end so that peaks inside the truncation tail (FALSE median 65 bp, IQR 49-83) are never confirmed. Expected effect on the PacBio panel (rule B): 56 TP / 31 FP re-admitted, +37 novel truths, novel recall 0.875 -> 0.899, novel-call precision 0.621 -> 0.622, F1 0.9423 -> 0.9431; on ONT with its calibrated 6.9 the rule admits 0/0 (unchanged 0.8669), whereas a fixed 3 on ONT would cost 32 FP for 0 TP (F1 0.8637), so the floor must only replace a degenerate calibration.
2. Add the splice-site test to the containment decision: a contained variant whose internal end lies within 10 bp of any splice site of its container is merged unconditionally (490/510 PacBio FALSE fragments and 237/465 ONT fragments are reads that lost a short first exon and pile up at the exon-2 acceptor). Rule G (splice-site exclusion AND ratio > 3 AND dist >= 100) gives 36 TP / 6 FP, +24 truths: novel recall 0.890, precision 0.625, F1 0.9433 on PacBio; on ONT 0 TP / 19 FP with a fixed threshold, 0/0 with the calibrated one. The same check belongs in the locus builder: the clipped-exon test (at_splice_site with snap_tol 5 bp, exact acceptor key, clip >= 10 bp) misses alignments that extend 5-9 bp into the intron or carry < 10 bp of clip; widening the tolerance to ~10 bp and keying on the nearest acceptor would keep these pile-ups from becoming end clusters at all (cleaner -fam/search sets), at the cost of the 32 TRUE artificial whole-exon truncations in this benchmark (31 truths, 14 not recoverable otherwise).
3. Optional, larger gain but two caveats: fit the contained variants (as in layer_L1noconfirm) and re-admit them when lrt > 100 delta OR rule B holds, provided no container is an annotated transcript: 65 TP / 8 FP, +47 truths on PacBio (novel recall 0.905 = search level, precision 0.629, F1 0.9443); ONT 1 TP / 0 FP. The lrt part needs the pipeline reordered (exclude after the fit) and the positional LRT is kernel-dependent (50 FP on ONT without the container condition); the container condition is perfectly clean here only because no truth novel in this benchmark is a truncation of an annotated transcript (all 754 TRUE excluded candidates sit in novel ENSMUST containers), which real data will not guarantee.
4. In every variant, keep chain-level deduplication: a re-admitted variant whose intron chain equals a called candidate's chain stays a family member (771 such candidates on PacBio; 671 would be duplicate TPs, 100 duplicate FPs under intron-chain scoring). Known-chain end-variants are not flooded by any rule (<= 9 of 1,884 admitted).

**Caveats.** Implied panel metrics add the admitted candidates to the fixed L1 -rep call set without refitting; a real run would refit thetas and could change representatives (the noconfirm run lost 28 known truths through family changes, which is not modelled here). Labels are intron-chain matches (gffcompare '=' semantics); end accuracy is not scored, so end-variants with a called chain count as duplicates rather than as new isoforms. Truth counts follow summary.tsv (1,541 novel truths; 4 ENSMUST with annotated chains are scored as known) and 'truths' counts distinct transcript ids, so identical-structure duplicates (mouse_artificial_in_hs_dups) inflate 48 chains to 51 ids. The ratio uses the fitted exponential kernel expectation, which is misspecified on both datasets (expected -> 0 far from the TSS on PacBio; ONT intervals anti-conservative), so the fixed floor of 3 is empirical, not calibrated. The strongest TRUE/FALSE separators partly reflect the LRGASP simulation: artificial novels are nested in ENSMUST families (hence no TRUE variant with an annotated container), 39% of TRUE truncations start exactly at an exon boundary (whole-exon truncation), and the FALSE pile-ups arise from the simulator's 5' truncation plus minimap2's handling of short first exons; real data may differ on all three. Soft-clip statistics were computed only for the decision set (read 5'/3' end within 60 bp of the internal end) and the clip-fraction rule is not recommended on its own (AUC 0.21 direction only; PacBio TRUE q90 = 0.97 because some true novel first exons are themselves unaligned). ONT conclusions rest on 3 TRUE candidates / 2 truths, i.e. the ONT statement is only that re-admission cannot gain and can lose. Thresholds (ratio 3, 100 bp, 10 bp) were chosen on the same panel they are evaluated on; a dev-panel check (eval/panel_dev.tsv) was not run.

**Skeptic verdict (refuted=False).** Re-derived independently from layer_L1/oracle/solve.identify.tsv, solve.ends.tsv, loci.jsonl, eval tables and truth_expressed.gtf (lambda 8, prior g0, panel_heldout loci; label = intron chain of an expressed truth transcript inside the panel; script at /tmp/claude-13757/-scratch1-txp-discovery-recomb2027/5f8fb204-5ef1-4e7e-b51b-6401e9329b55/scratchpad/reviewer/recheck.py).

Definitions/denominators: correct. Baseline = summary.tsv heldout oracle-lambda8.g0-rep row exactly (14,149 preds / 13,179 TP / 10,543 of 11,057 truths; 2,496 novel calls at 0.6210; novel recall 0.8748; F1 0.9423). Fit statistics taken from layer_L1noconfirm (the no-containment ablation, correct choice; layer_L1nomin is the min_unique-0 run and is not used). ratio* confirmed from solve.identify.txt: PacBio 2,804.4 (n=5,943), ONT 6.917 (n=199,937).

Decision set (PacBio): excluded novel multi-exon candidates in L1 = 3,249, all with a container; novel-chain D = 1,365 (754 TRUE / 611 FALSE), n_unique = 0 for all 1,365 (exact); D_dup 771 (671/100), D_new 594 (83/511) (exact); 51 distinct unrecovered ENSMUST truths reachable (exact); 47 truths recovered by noconfirm-rep but not L1-rep, 46 of them ENSMUST (matches report's 47/48 and the analyst's 46). 0/754 TRUE have an annotated container (exact). AUC of internal-end distance 0.892, ratio 0.865, medians 265 vs 65 bp, q10-q90 85-621 vs 38-153 (exact).

Rule B: with 'every internal end >= 100 bp inside' (the analyst's i_dist_min semantics) I get 56 TP / 31 FP / 37 truths, implied novel precision 0.6218, novel recall 0.8988, F1 0.9431 (exact). If distance is tested only on the weaker-ratio end the rule admits 61 TP / 31 FP / 39 truths (5 extra, all TRUE) — a definitional choice, 9% relative, within tolerance; the report should state 'every internal end'. Rule 3 numbers reproduce: B & no annotated container 56/7/37; lrt>100 delta & no annotated container 43/2/44 (report 43/3); (B OR lrt>100 delta) & no annotated container 65/8/47 (exact). Splice-site coincidence: 491/510 FALSE and 36/82 TRUE within 10 bp of a container splice site (report 490/510, 32/82); G = 34 TP / 4 FP / 23 truths (report 36/6/24); E = 46/19/33 (report 51/21/37, ~10%, my splice-site distance implementation differs slightly; not a headline number).

ONT: D 488 (13/475), D_new 468 (3/465), 2 truths, all n_unique 0 (exact); fixed ratio>3 & dist>=100 admits 0 TP / 32 FP (implied F1 0.8637), calibrated 6.917 admits 0/0 (exact).

Spot check (5 reads, PacBio BAM): FALSE fragment L146_chr1_+_9942922_9985498 path 7-8-...-17 (excluded member, 36 compatible reads, internal 5' end 46 bp inside container ENST00000377205.6 whose first exon is 41 bp): all 5 reads at the internal end start 1 bp upstream of the exon-2 acceptor with 5-38 bp 5' soft clips and all 5 map to ENST00000377205.6 in read_to_isoform — the 'lost short first exon' mechanism is confirmed.

Did not hold / minor: Table 1 'FALSE with annotated container 415/611' is not derivable — I get 375 (most-compatible container) or 405 (any container); peripheral. The recommendation's numbers all reproduce; the residual caveats the analyst already states (no refit, thresholds tuned on the evaluation panel, ONT rests on 3 TRUE candidates) remain the real limits. Side observation: ONT ratio_polya_star = 0 in solve.identify.txt (polyA 3' ends effectively auto-confirmed on ONT), worth a look but outside this claim.

**Corrections.** Rule B 'internal end >= 100 bp inside the container' must read 'every internal end' (min over both differing ends); with the weaker-end-only reading the rule admits 61 TP / 31 FP / 39 truths rather than 56/31/37. Table 1 'FALSE with annotated container 415/611' should be 375/611 (most-compatible container) or 405/611 (any container). Minor: splice-site coincidence 491/510 FALSE, 36/82 TRUE; 'lrt > 100 delta AND container not annotated' 43 TP / 2 FP; rule E 46/19/33 and rule G 34/4/23 by my splice-site distance (report 51/21/37, 36/6/24).