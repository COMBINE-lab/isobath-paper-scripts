# Annotation-recovery study (multi-agent, 2026-09-06/07)

# Annotation-commit / novel-discovery decision — implementation plan ("CtD-ID")

**Spine:** Design 2 (Commit-then-discover; judges' totals 30/32/27 = 89, best on two of three panels).
**Grafts forced by the refutations:** (a) the final commit decision is Design 3's profile LRT against the *full* candidate set A ∪ Ŝ, not against the annotation alone (fixes D2's conditioning bias, replaces its verification sweep); (b) the search keeps the v14 measure this week — Judge 3's re-solve shows the span background in the search needs λ re-swept (PacBio F1 0.930 → 0.889 at λ8) and blooms fragments/junction-error paths on ONT (known recall only 0.57–0.69); (c) D2's hard fragment deletion becomes Design 3's ambiguity-family membership; (d) D2's EB prior (0.39 nats, circular fixed point) and D1's Beta-Binomial are dropped from the decision; only D1's forced annotated evaluation, negative control and truth-sparsification test are kept; (e) positional-only commits (0.37 precise) are exposed by an evidence decomposition rather than hidden in a headline.

---

## 1. What the best tools actually do

- **Bambu — the annotation is the unpruned candidate set, partial reads count in full, report by mass.** `combineWithAnnotations` appends the entire annotation to the novel set (utilityExtend.R:638/657); `addEmptyRC` forces every annotated transcript into the EM design (quantify_utilityFunctions.R:204-217); a partial read gets the *identical* weight `rcWidth·d_rate/1000` under every compatible isoform (:359-361), so ends carry no likelihood; reporting is `count > 5e-6` after an unpenalised EM started uniform (em.cpp:21, bambu-quantify.R:32). ONT known recall 0.947 decomposes as chain-equal 0.440 + unique-vs-annotation 0.446 (precision 0.876) + even-split ties 0.061 (precision 0.559). Novel classes splice-compatible with an annotated transcript within 35 bp are absorbed (`remove.subsetTx`, utilityExtend.R:83-88) — the source of its 0.22/0.59 novel recall.
- **StringTie3 — guides are zero-cost candidates, assembled first, exempt from every filter.** A guide is "covered" as soon as each intron is seen in one read after ±25 bp snapping (rlink.cpp:14318-14344, 16740/16795); it gets a synthetic backbone with abundance 0 and unconditional hardstart/hardend (5841-5843, 5916-5917); guides sort first (`longtrCmp` 1113-1127); in `long_max_flow` every compatible partial transfrag adds capacity to the source *and* sink edges (8946-8951), so truncated reads supply the ends the guide lacks; `t_eq` predictions bypass readthr/isofrac/length/witness (19241, 18987, 10330). 67% of its ONT multi-exon reference calls have no full-chain read; 1,449 have cov < 1.
- **IsoQuant — commit on two-ended unique support, min_known_count = 1.** A known is emitted when ≥1 uniquely assigned read starts within 50 bp of the TSS and ≥1 (possibly different) ends within 50 bp of the TES (assignment_based_constructor.py:92-99, 241-244); ISM truncation costs 0 (isoform_assignment.py:271-279); a unique FL path (ISM allowed) is replaced by the full annotated model (fl_graph_constructor.py:125-141); `detect_similar_isoforms` swallows every novel sub-path of a reported known (model_filter.py:218-220). Ambiguous reads (42% of ONT) support nothing — hence 0.70 recall at 0.97 precision.
- **LRAA — a free pseudo-read plus containment scoring.** Each annotated transcript is injected as a MultiPath with one pseudo-read (pylib/LRAA.py:2161-2178); a candidate's score is the count of *all* reads whose partial path lies inside it (Scored_path.py:24-37), so the full annotated path out-scores every read-derived path, is selected first and absorbs the reads; emitted even at zero reads unless contained (min_path_score 1, pylib/LRAA.py:554-555); survival then needs 1% of gene reads assigned uniquely (TranscriptFiltering.py:202-209); degradation pruning collapses contained isoforms (263-490).
- **Common structure, none of it probabilistic:** annotation = candidate set; partial reads are full evidence for the annotated path; novel sub-structures of a reported known are suppressed (`remove.subsetTx` / `included_pred` / `detect_similar_isoforms` / `prune_likely_degradation_products`); no truncation kernel, no background component, no multiplicity control. Their known-call precision here (0.86–0.97) is propped up by the benchmark: 58% (ONT loci) / 68% (PacBio) of annotated multi-exon isoforms are expressed and 62% of expressed genes express *every* annotated isoform (Analysis B T8).

## 2. Why we miss known isoforms (ONT, 2,280 Bambu-recovered misses at λ8 g0)

- **Not the penalty.** Under g0 the annotated path is free; forcing it into the final support gains ≤ 1e-6 nats for 2,080/2,263 (91%) and > 1 nat for 72 (3.2%). λ0.5 g0 recovers 8%; λ8 guided 0.3%.
- **Not competition with selected paths sharing the interior.** Median 65 reads (71% of T-compatible reads) are compatible with *no* selected path; 95% of misses carry ≥1 junction absent from every selected path; T is a sub-chain of a longer selected path in 3.3%. Relation to the selection: 38% unrelated, 30% the solver chose a *fragment* of T (86% novel peak-bounded), 26% end-differing overlap.
- **The background's measure absorbs the reads.** q_c = 1/#classes is a saturated model over observed classes: ε·q_c ≈ 5e-5–4e-4, whereas L1 for a doubly truncated read of a 3–5 kb transcript is ≈ 1e-5–1e-4 (two 20-bp exponential bin masses). 74% of T-compatible reads (94% of T's unique reads) have L_cT < ε q_c even at θ_T = 1; a median 85% of a target locus's reads are posterior-assigned to noise. Recall tracks the ratio (0.19 when L_cT/εq_c < 0.1 → 0.55 when > 3) and length (0.59 < 1 kb → 0.11 > 5 kb).
- **Read-end peaks turn truncation pile-ups into "full-length" fragments.** 64% of reads have at_start at a non-annotated peak (17% at an annotated TSS); a both-ends-flagged read gets (1−t5)(1−t3)(1−pa) = 1.06e-2 under a peak-bounded fragment vs ≈ 2e-5 under the true isoform; median 7 peak sources / 4 peak sinks per target locus; 54% of all λ8 g0 ONT calls are nj = 0 end-fragments (novel-call precision 0.195).
- **Search:** the 72 positive-gain misses (up to +18 nats, e.g. ENST00000393008.7) pass the gradient and screen tests but never enter the top-10 shortlist.
- **What fixing the measure buys and what it does not.** Fixed-support counterfactual with a span-density background: 95% of misses enter (median 253 nats). But the *joint re-solve* under that background (Judge 3): ONT known recall 0.597 at λ8 (fragments 601 → 3,693, novel-junction calls 367 → 1,799, novel precision 0.067); PacBio F1 0.889 at λ8, recovering only at λ32 (0.938). The measure fix must therefore be applied where fragments cannot out-bid annotated paths — on a restricted candidate set — not in the enumerative search.
- **Ceiling and prototypes.** 88.7% of ONT known truth (87.2% of the no-FL stratum) have ≥1 read whose chain is unique among the locus's annotated transcripts; the unique≥1 rule is 0.960 precise at 0.887 recall; the zero-unique stratum is 14.3% expressed (Bambu reports it at 0.559). D2's stage-1 prototype: ONT known recall 0.908 (no-FL 0.898) at precision 0.890 (0.961 on ≥1-unique-class commits), PacBio 0.965/0.994. D3's layer: ONT Tier-1 0.915/0.897, novel-call precision 0.199 → 0.424, F1 0.444 → 0.869; PacBio F1 0.937 → 0.948.

## 3. The mechanism

Notation: classes c (counts n_c, N = Σn_c); enumerated paths P; annotated paths A ⊆ P (`BuiltLocus.annotated_paths`); L_cp the L1 likelihood; w = OFFSET_BIN = 20 bp; E = exonic span (Σ segment lengths); B = ⌈E/w⌉; Δ = ½·log N.

### 3.1 One likelihood measure for decisions
```
y_c(θ) = (1−ε) Σ_p θ_p L_cp + ε u_c,      u_c = 1 / (B(B+1))
```
(uniform density over ordered start-bin ≤ end-bin pairs × 2 poly(A) states — the same outcome space L1 is a density on). **Snap-window pricing (D2):** a class whose at_start (at_end) flag was produced by snapping to an admissible end within ±50 bp, evaluated under a path for which that boundary is interior, receives the kernel mass over W = 2·end_snap_tol = 100 bp centred on the boundary instead of one 20-bp bin (measured +2.3 pts known-call precision).
**ε** is re-estimated under this measure (free-ε EM on single-isoform loci with ≥ em_min_reads reads, median), not carried over from the class-uniform fit. The chain-count variant u_c/K is an ablation, with the per-locus log K (median 3.9 nats, > Δ in 92% of ONT loci) reported as the decision's sensitivity until an artifact density is estimated from data (week 2, §6).

### 3.2 Candidate generation (search — measure unchanged)
The v14 objective, background (`with_uniform_noise`, v14 ε̂) and constants are kept: λ0 = 8·Δ for novel paths, λ_J = 1 per novel junction, annotated paths free (g0). One change: the forward step evaluates `gradient shortlist ∪ {a ∈ A \ S : compat(a) > 0}` (D1's forced evaluation; closes the 72 search misses). Output Ŝ. Loci above `--path-cap`: Ŝ = ∅. This keeps the PacBio novel-chain result (0.971) unchanged by construction; the span-measure search with λ re-swept and commits pinned is a scheduled ablation, not the default.

### 3.3 Commit / identification layer on C = A ∪ Ŝ (A alone above the cap)
Fit θ̂ = argmax ℓ(θ) on simplex(C) under §3.1 (warm start: annotated columns first, then Ŝ — the "guides first" order, as initialisation only).
```
LRT(p)   = ℓ(θ̂) − max_{θ: θ_p = 0} ℓ(θ)          identified  ⇔  LRT(p) > Δ
[θ_lo, θ_hi](p) = {θ_p : ℓ(θ) ≥ ℓ(θ̂) − Δ}          (profile-likelihood interval, bisection on fixed-coordinate EM)
τ(p)     = Σ_c n_c · 1[p is the only candidate in C compatible with c]
```
**Evidence decomposition.** LRT0E(p) is the same statistic under L0E (compatibility × end-flag terms, kernels set to 1 — L1 with the positional information ablated) on the same C. `evidence = discrete` if LRT0E(p) > Δ (unique classes or trusted end flags carry the decision), else `positional`.

**Novel-end rule (containment as family membership, not deletion).** A novel candidate f with nj(f) = 0 whose intron chain is a sub-chain of chain(g) for an identified g ∈ C (annotated *or* novel) and whose non-annotated ends are all *unconfirmed* is not a separate call: it joins family(g). A novel end is confirmed if it is an annotated TSS/TES, a poly(A)-supported sink (≥ min_polya_reads = 3, builder constant), or passes the end test below. Every other novel candidate (nj ≥ 1, or a junction combination contained in no identified chain, or a confirmed novel end) is a call iff LRT(f) > Δ under L1.

**End test (replaces D3's uncalibratable Poisson test).** For novel end e: n_e = reads flagged at e; μ_e = (1−ε)·N·Σ_{g identified, e interior to g} θ̂_g·t·κ_g(e), κ = kernel bin mass at e's distance from g's end. H0: n_e ~ NegBin(μ_e, φ). φ (per dataset, per end type) is calibrated on single-isoform loci so that the fraction of non-annotated peaks passing at level α/B (Bonferroni over the locus's B bins) equals α = 0.05 — an empirical null that absorbs the lumpiness that made the Poisson version pass 56% of null peaks. If no φ achieves this, the test is off and confirmation = annotated/poly(A) only. (On ONT this will confirm almost nothing; on PacBio, scale5 = 78 bp, it is what can rescue nested true novel isoforms that L0E loses.)

**Families.** Nodes: non-identified candidates with ≥1 compatible read, plus end-variant members; edges: shared class with n_c > 0; an identified container anchors its end-variants' family. An un-anchored family is reported iff its joint LRT (all members set to 0) > Δ, with a profile interval on Σθ. Representative: the identified anchor; else the key (annotated, MANE_Select, Ensembl_canonical, #introns, θ̂) — the one place the annotation tie-breaks, labelled as such.

**Quantification.** Refit θ on R = identified ∪ representatives (so unreported fragments cannot hold mass); report θ̂_R with its interval; θ on full C as a secondary column.

### 3.4 Reporting rule
Three GTFs per (λ, prior): `.id.gtf` = Tier 1 (identified; attribute `evidence ∈ {discrete, positional}`), `.rep.gtf` = Tier 1 + representatives of reported families, `.fam.gtf` = Tier 1 + all members. Headline and tool comparisons use Tier 1, with the discrete/positional split shown; `.fam.gtf` is the Bambu-comparable, prior-dependent row. All calls carry `lrt, theta, theta_lo, theta_hi, tau, family_id, representative_of`.

### 3.5 Parameters and how each is set
| quantity | value | how set |
|---|---|---|
| ε | per dataset | free-ε EM on single-isoform loci under §3.1, median (re-estimated) |
| t5, t3, scale5, scale3, polya_sens, polya_fp | per dataset | existing `estimate_end_model` (unchanged) |
| Δ | ½·log N | BIC unit already used for λ0; recall/precision curve over {1,4,8}·Δ reported, not chosen |
| m = 8, λ_J = 1 | inherited | frozen v14 search constants; untouched this week, re-swept only in the span-search ablation |
| w = 20 bp, end_snap_tol = 50 bp (W = 100), min_polya_reads = 3 | inherited | locus-builder constants |
| φ5, φ3 | per dataset | empirical-null calibration on single-isoform loci (α = 0.05 fixed by convention) |
| π̂_K (expressed fraction of annotated isoforms per K) | diagnostic | computed from commits, used for nothing; compared with the truth curve |
| annotation | structural only | candidacy + zero search penalty + family tie-break; no numeric prior |

## 4. Implementation steps (Rust), ≈ 5.5 engineer-days + 0.5 day of runs

1. **isobath-likelihood** (`crates/isobath-likelihood/src/lib.rs`, 0.75 d): `LikMatrix::with_span_noise(eps, exonic_span_bp)` (q_c = 1/(B(B+1)); `with_span_k_noise` for the ablation); `EndModel.snap_window: f64` (serde default 0.0) applied in `EndModel::prob` when a flagged end is interior to the path; `LikelihoodModel::L0E` via `EndModel::prob_flags(i, j, m, polya, at_start, at_end)` (no kernels); `LikMatrix::columns(&[usize]) -> LikMatrix` (CSR column subset, counts/noise kept); `LikMatrix::support_unique_counts(&[usize]) -> Vec<f64>`. Tests: doubly truncated read of a 3 kb path has L_cT/(ε u_c) > 1 at ε = 0.06; `l1_sums_to_one_over_end_outcomes` extended for the snap window.
2. **isobath-solve, search fix** (`crates/isobath-solve/src/lib.rs:284`, 0.25 d): `local_search` takes `forced: &[usize]`; forced candidates with compat > 0 are appended to `cands` regardless of `grad[p] > base` and are never cut by `take`; `select_forced(lik, penalties, cfg, forced)` wrapper, `select` unchanged. Test: exported problem for L38619 (E4) selects ENST00000318204.5 (+6.6 nats).
3. **isobath-solve, identification** (1.5 d): `em_fit_fixed(lik, support, fixed: &[(usize, f64)], init, cfg)` (coordinates held at a value, rest renormalised; `em_fit` = no fixed); `lrt_drop(lik, support, p, theta_hat, ll_hat, cfg)`; `profile_interval(lik, support, group: &[usize], ..., delta) -> (lo, hi)`; `pub fn identify(l1: &LikMatrix, l0e: &LikMatrix, cands: &Candidates{annotated: Vec<bool>, novel_junctions: Vec<u32>, chains: Vec<Vec<(SegId,SegId)>>, novel_ends: Vec<(bool,bool)>, confirmed_ends: ...}, delta, cfg) -> Identification{theta, lrt, lrt0e, lo, hi, tau, tier, evidence, families: Vec<Family{members, anchor, joint_lrt, reported, lo, hi, representative}>}` (union-find over shared classes); `end_confirmation(classes, cands, theta_hat, end_model, phi, alpha) -> HashMap<(EndKind, SegId), bool>` with `calibrate_end_dispersion(single_isoform_loci, alpha) -> (phi5, phi3)`. Tests: fragment of an annotated path with peak ends → family member, not a call; two annotated siblings sharing all reads → reported family, member lower bounds 0; novel-junction path with 3 unique reads identified at N = 100; `em_fit_fixed` with no fixed equals `em_fit`.
4. **isobath CLI** (`crates/isobath/src/solve_loci.rs`, 1 d): flags `--forced-annotated` (default on), `--identify` (default on), `--identify-noise span|span-k|uniform`, `--identify-delta bic|<mult>`, `--snap-window 100`, `--novel-lik l1|l0e`, `--end-confirm annot|annot+polya|nb:<alpha>`, `--family-rep annotation|theta`, `--identify-over-cap` (A-only candidate set from `BuiltLocus.annotated_paths`, no enumeration). `estimate_noise_eps` gains a measure argument (re-estimate ε under span). Per locus: `select_forced` → C = A ∪ Ŝ → `lik.columns(C)` (L1 with snap) and `LikMatrix::build(L0E, ...)` → `end_confirmation` → `identify` → refit on R. Outputs: `{prefix}.lambda{m}.{prior}.{id|rep|fam}.gtf` (attributes `tier, evidence, lrt, theta, theta_lo, theta_hi, tau, family_id`), `paths.tsv` + columns, `families.tsv`, `ends.tsv` (n, n_pa, μ, p, confirmed), `commit.tsv` (every annotated path's LRT/LRT0E/decision), `annotprior.txt` (π̂_K diagnostic, φ5/φ3, ε under both measures).
5. **isobath-locus** (0.25 d, off the critical path): `annotated_paths` entries carry `gene_id` and GTF `tag`s (MANE_Select, Ensembl_canonical) with serde defaults so the frozen v14 `loci.jsonl` still loads (representative falls back to θ̂).
6. **python/eval_gtf.py** (1 d): `--tier` attribute filter; novel-call categories (fragment / known_chain_novel_ends / novel_combination / novel_junction); strata (FL vs no-FL, unique-support bins 0/1-4/5-19/≥20, K bins 1/2/3-4/5-8/≥9, length < 1/1-2/2-3/3-5/> 5 kb); π̂_K vs truth; interval coverage against per-read truth fractions; LRT reliability curve; `scripts/make_decoy_annotation.py`; truth-sparsification runner on the Gate -1C read-removal machinery. `mip_oracle.py` needs no change (search unchanged); a pinned-column variant only for the span-search ablation.
7. **Runs** (0.5 d wall): frozen v14 `loci.jsonl` for ONT and PacBio, no rebuild; a configuration ≈ 5–10 min per panel; Gate -1C three BAMs ≈ 2 h.

## 5. Evaluation plan

**Ablation ladder** (one factor per step; both held-out panels; three reporting rows per step: Tier 1 with discrete/positional split, +rep, +members):
0. v14 λ8 g0 (frozen reference).
1. + forced annotated forward evaluation (search fix only; report Jaccard of the novel chain set in Ŝ vs v14).
2. + layer with the v14 class-uniform background — **negative control: known recall must move ≤ +0.02**.
3. + layer with span background, L1 for all candidates, no family merge (this is where the recall must appear).
4. + snap-window pricing.
5. + end-variant family merge (confirmation = annotated/poly(A)).
6. + NB end confirmation (report its null pass rate on single-isoform loci and φ).
Ablations at step 6: `--novel-lik l0e`; `span-k` background; Δ ∈ {1,4,8}·½ log N; ε fixed vs re-estimated; histogram kernel (only where monotone); span-measure *search* at λ ∈ {8,16,32,64} with commits pinned (week 2; acceptance: Pareto over v14 on PacBio as λ32 was).

**Numbers to reach or beat (held-out; ONT 2,102 loci, 3,753 known / 323 novel, no-FL 3,200; PacBio 3,327 loci, 9,512 / 1,545):**

| metric | v14 λ8 g0 | must reach | best tool |
|---|---|---|---|
| ONT known recall, Tier 1 | 0.323 | ≥ 0.90 | Bambu 0.949 |
| ONT known recall, no-FL stratum | 0.239 | ≥ 0.89 | Bambu 0.899 |
| ONT known-call precision, Tier 1 / discrete-evidence subset | 0.901 | ≥ 0.89 / ≥ 0.95 | Bambu 0.905, unique≥1 rule 0.960 |
| ONT novel recall | 0.533 | ≥ 0.52 (≤ 1 pt loss) | StringTie3 0.446 |
| ONT novel-call precision | 0.195 | ≥ 0.40 | Bambu 0.483 |
| ONT aggregate F1 | 0.439 | ≥ 0.85 (beat StringTie3) | Bambu 0.891 (stretch) |
| PacBio aggregate F1 | 0.930 | ≥ 0.940 | Bambu 0.931 |
| PacBio known recall / known-call precision | 0.961 / 0.997 | ≥ 0.965 / ≥ 0.99 | Bambu 0.978 / 0.976 |
| PacBio novel-chain recall (report metric) | 0.971 | ≥ 0.96 default; ≥ 0.97 in the no-merge ablation | LRAA 0.676 |
| PacBio novel-call precision (report metric) | 0.719 | ≥ 0.72 | — |
| Gate -1C targeted novel recall (nofl / trunc_deg / trunc_heavy) | 0.70–0.76 / 0.73–0.85 / 0.65–0.81 | within 2 pts of each range | StringTie3 0.37–0.39 |
| Gate -1C targeted known recall | 0.73–0.83 | ≥ 0.85 | StringTie3 0.85–0.90 |
| PacBio interval coverage of truth read fraction (Tier 1 ∪ rep) | — | ≥ 0.85 | — |

**Unconfounding the novel result.** The layer never adds a novel candidate and the search measure is unchanged, so any novel-recall change is attributable to (i) the forced annotated columns altering Ŝ (step 1 Jaccard), (ii) LRT demotion (step 3), (iii) family merge (steps 5–6); every lost novel truth is classified as LRT < Δ / merged into a true container / merged into a false container, with a paired per-locus McNemar test vs v14. Novel-call precision is reported per category so fragment removal is not confounded with junction-error changes; distinct-chain counts accompany every precision figure (gffcompare counts known-chain end-variants as matches).

**Generalisation controls (run in week 1, not deferred):** (a) decoy over-annotation — one exon-skip and one alternative-combination decoy per expressed multi-exon gene added to the GTF for *all* methods; decoy commit rate at Δ is the empirical FDR, target ≤ 0.05 for Tier 1; (b) truth sparsification on dev loci — remove all reads of a random 50% of expressed annotated isoforms; their Tier-1 commit rate must fall to ≤ 0.05 and π̂_K must track the induced rate; (c) hidden-known stress — drop 50% of expressed annotated transcripts from the annotation given to all methods and report their recovery as novel structures; (d) Tier-1 precision by K (1 / 2 / 3-4 / 5-8 / ≥ 9) against the truth's expressed fraction (0.87 → 0.36); (e) reference rows: annotation-everything (0.726 / 0.993) and unique≥1 (0.960 / 0.887).

**Exactness:** the search is unchanged, so the v14 MIP agreement (84/100) stands; the layer is checked against exact enumeration of subsets on 200 loci (|Δ p_incl| of identification decisions).

## 6. Risks, and how the paper presents the annotation prior

**Risks (ranked):**
1. **Chain-unique junction-error reads.** One doubly truncated read unique to an unexpressed exon-skipping sibling is worth 3–5 nats > Δ ≈ 2.3–3.5, and 18% of ONT reads carry a wrong junction; D3 measured 18.6% of non-expressed annotated candidates identified (median LRT 36); Bambu shares this (0.905). Week-2 item, specified now: a typed junction-error alternative in the class `alts` (nearest annotated-junction chain, weight ρ estimated from single-isoform loci), raising the bar to ~5 error reads.
2. **Positional-only identifications are 0.37 precise** (D2 tier 2, 462 ONT calls) because the independent exponential kernels are misspecified (ONT interval coverage 0.52). They stay in Tier 1 by the rule but are labelled `positional`; the discrete subset is what we compare with tools on precision. If the split shows positional-only precision below 0.5 on both datasets, the paper reports them as a family-grade tier, not as calls.
3. **Unconfirmed end-variants are never separate calls** — the same limitation as every tool, honest on cDNA without poly(A); PacBio cost ≤ 1.9 pts novel-chain recall unless the NB test has power; the no-merge ablation row is always shown.
4. **Background normalisation is chosen, not identified** (log K ≈ 3.9 nats/read between the two natural choices); ε is re-estimated, the sensitivity is reported, and the week-2 fix is an artifact density estimated from the chain-inconsistent reads of single-isoform loci in L1's measure.
5. **Two measures in the pipeline** (v14 search, span layer) is deliberate staging, bounded by the negative control and by the span-search ablation; a single measure requires the λ re-sweep and the chain-error model first.
6. **Above-cap loci** (26% ONT) get annotated-only identification: novel isoforms there stay undiscovered and their reads can inflate annotated siblings — reported as a separate stratum.
7. **The benchmark's permissive prior** (58–68% expressed) makes every commit rule's precision here an upper bound; the decoy and sparsification results are the only defensible evidence and go in the main text.

**How the paper states it.** The annotation enters in exactly three structural places and nowhere numerically: (i) every representable annotated transcript is a candidate and is always evaluated (as in all four tools); (ii) annotated paths pay no structural penalty in the search, and *every* candidate — annotated or novel — must pass the same likelihood-ratio test at the BIC unit against the full candidate set; (iii) inside a non-identified family the annotated (MANE/canonical) member is the reported representative, labelled as a tie-break. There is no learned or fitted annotation weight; π̂_K is shown as a diagnostic against the truth curve, never used. Tables carry Tier 1 (with the discrete/positional split), +representatives, and +members, the last labelled prior-dependent and Bambu-comparable; the residual gap to Bambu's 0.949 is documented as the zero-evidence stratum (14% expressed here, reported by Bambu at 0.56 precision) rather than closed by a prior. We state what the model does not yet do: no chain-error component, no discovery of novel ends without end-specific evidence, and no single-measure joint search — each with the measured consequence and the scheduled fix.

## Appendix: raw agent outputs

See `annotation_recovery_study.json` (tool notes, analyses, designs, judgments).
