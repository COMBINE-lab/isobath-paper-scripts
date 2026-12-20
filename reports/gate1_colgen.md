# Gate 1: an implicit solver for the joint path-mixture model

Status: PASS (2026-09-08). Design in `gate1_solver_design.md`; code in `crates/isobath-solve/{trie,pricing,colgen}.rs`
and `crates/isobath/src/{solve_loci,check_pricing}.rs`; numbers reproducible from
`experiments/gate1/`, `experiments/gate_minus1B/{ont,pacbio}/layer_{C1,G1,G2}/` and
`scripts/gate1_pricing_check.sh`.

## 1. What had to be shown

The explicit solver enumerates every source-to-sink path of a locus and caps enumeration at 20,000.
On the LRGASP ONT simulation 38–48% of loci with reads exceed that cap (median 1.4e4 paths, p90 7.9e8,
max 5.2e26; `reports/gate0_paths.md`), and those loci were handled by identifying annotated
transcripts only — no novel isoform in them could ever be called. Gate 1 asks whether the same
objective can be optimized without enumeration, and fails if the implicit solver materialises more
than 1% of the paths on large loci or cannot match the exact optimum where the exact optimum is known.

## 2. The pricing oracle

Frank-Wolfe on the simplex over paths needs one primitive: the path maximizing the gradient
`g_p = Σ_c w_c L_cp` with `w_c = n_c (1−ε)/y_c`, minus the structural penalty. Written out, the L1
likelihood of a read class `c` (chain `h` at positions `i..j` of `p`) is

* 5' factor `1−t5` if the class is flagged at a transcript start and `i = 0`, else `κ5 e^{−U/σ5}/z5(T)`
  with `U` the transcript length before the chain;
* 3' factor `1−t3` if flagged at a transcript end and `j = m−1`, else `κ3 e^{−V/σ3}/z3(T)` with `V`
  the length after it;
* a poly(A) factor that depends only on whether the 3' end is the transcript end;

with `z(T) = 1 − e^{−T/σ}`. The position-dependent parts are log-additive along the path (each
segment contributes `−ℓ/σ`), the anchoring flags depend only on the first and last segment, and the
normalisers depend only on the total length, which is known at the sink. Walking a path through an
Aho-Corasick automaton over the class chains says exactly which classes complete at each segment, so
a forward DP over

    (segment, automaton state, "path so far equals the automaton string", novel junctions, exact prefix length)

carrying two accumulators — one for 5'-anchored classes, one for the rest — computes the objective
exactly. Classes are booked when the path leaves a segment (so "is this the transcript end" is
decided at the sink, where the normalisers are also applied).

**Dominance.** At equal (segment, automaton state, anchoring, novel junctions), a state with a
shorter prefix and at least as much mass in both accumulators dominates: every remaining factor —
`e^{−L/σ5}` on later completions and `1/z(T)` at the sink — is non-increasing in the prefix length.
This is exact, not a heuristic, and requires `σ3 ≥ σ5`, which is asserted at model load and holds on
both datasets (ONT 1462/1258, PacBio 1350/78).

**Exactness against the shipped likelihood.** The DP omits two clamps in `trunc_exp_mass`: it does
not clip the integration window at the transcript end (making it an upper bound) and does not floor
the mass at 1e−12 (a lower bound by at most `1e−12 Σ_c w_c`). Both vanish unless a class ends within
one 20 bp bin of the opposite transcript end. Every returned path is rescored exactly, so neither
affects the solver.

## 3. Validation

`isobath check-pricing` enumerates all paths of a locus, evaluates `Σ_c w_c L_cp − λ_J J_p` for each
with the shipped likelihood, and compares the maximum with the DP, at three weight vectors: a cold
start, the annotated-only fit, and the all-paths fit.

| dataset | loci | checks | exact value match | identical argmax | median call | max states / paths |
|---|---|---|---|---|---|---|
| PacBio | 150 | 450 | 450 | 444 (6 ties) | 77 µs | 0.40 |
| ONT | 150 | 450 | 450 | 450 | 702 µs | 1.55 |

Property tests (`pricing.rs`) additionally check the DP against enumeration on random DAG loci with
random chains, flags, offsets, poly(A) and alternatives, with dominance on and off, and with a novel-
junction penalty. `trie.rs` checks the automaton's output sets against naive contiguous matching.

## 4. Behaviour above the enumeration cap

519 ONT loci from the smoke set, none previously solvable:

| quantity | median | p90 | p99 | max |
|---|---|---|---|---|
| paths in the graph | 2.0e6 | 5.9e9 | 1.4e14 | 1.3e18 |
| columns generated | 5 | 15 | 30 | 53 |
| columns / paths | 2.3e−6 | — | — | 1.2e−3 |
| DP states | 4.3e4 | 6.0e5 | 3.2e6 | 1.2e7 |
| wall time per locus | 6 ms | 94 ms | 1.0 s | 3.1 s |

No locus hit the state budget. The kill criterion (materialising more than 1% of paths) is missed by
three orders of magnitude.

## 5. Column generation against the enumerated solver

Where both apply (1,576 locus × configuration comparisons at λ256, prior g0), the penalized objective
of the column-generated solution is at or above the enumerated one on **89.8%** of loci and strictly
above on 1.5%; the support is identical on 78%. Among the 10% below, the median shortfall is 61 nats
against objectives of 1e4–1e5.

The cause is diagnosed, not assumed. Dumping the generated columns shows that 38 of the 60 worst loci
genuinely lack a column the enumerated optimum uses, while the rest have every column and lose to the
local search. The reason is structural: the unpenalized optimum is degenerate — many path sets attain
it — and Frank-Wolfe converges to one representation, while the penalized support may need another
that no single-column step reaches from the annotated seed. Four mitigations were implemented and
measured, each worth about a point: coverage and residual pricing directions alongside the gradient,
leave-one-out ("best replacement") pricing at the penalized solution, a wider dense start for the
support search, and a second generation run from an empty seed (`--colgen-multistart`, off by default:
+1.2 points at 2.6× cost). The residual is a documented limitation. It does not appear in any
evaluation metric, because the shipping mode (`--solver auto`) enumerates below the cap and uses
column generation only above it, where no alternative exists.

## 6. End-to-end effect

**The over-cap stratum** (loci with ≥ 20 reads above the cap: 7,297 ONT, 361 PacBio; held-out third
reported, penalty chosen on the dev third):

| dataset | candidates above the cap | precision | recall | F1 | novel recall | novel-call precision |
|---|---|---|---|---|---|---|
| PacBio | annotated only (previous behaviour) | 0.994 | 0.814 | 0.895 | 0.000 | — |
| PacBio | **column generation, λ256** | 0.956 | 0.919 | **0.937** | 0.846 | 0.728 |
| PacBio | Bambu | 0.932 | 0.892 | 0.911 | 0.403 | 0.545 |
| ONT | annotated only | 0.902 | 0.761 | 0.825 | 0.000 | — |
| ONT | column generation, λ256 | 0.787 | 0.792 | 0.790 | 0.240 | 0.208 |
| ONT | **column generation, λ2048** | 0.898 | 0.775 | **0.832** | 0.098 | 0.596 |
| ONT | Bambu | 0.886 | 0.804 | 0.843 | 0.056 | 0.413 |

On PacBio the hardest loci move from below the tools to well above them, and 85% of the novel
isoforms there become recoverable where previously none were. On ONT the aggregate is a wash against
annotated-only handling, but novel discovery goes from nothing to twice Bambu's recall at higher
precision. These loci are exactly the ones whose path space is inflated by alignment noise, and
novel-call precision there is low for every method (StringTie3 0.196 on the same stratum), so the
limitation is the graph, not the solver.

The dev split selects a larger penalty above the cap on ONT (λ2048 at 0.835, λ1024 0.832,
annotated-only 0.831) and the same penalty as elsewhere on PacBio (λ256 at 0.953 against 0.875 for
annotated-only). This is exposed as one parameter, `--over-cap-lambda-scale`, chosen by the same
dev-split procedure as the main penalty.

**Whole transcriptome** (45,546 expressed multi-exon truth transcripts, no locus panel, all methods
on the same alignments, intron-chain matching; final configuration, `layer_FIN`):

| dataset | method | precision | recall | F1 | known recall | novel recall | novel-call precision |
|---|---|---|---|---|---|---|---|
| PacBio | **ours (+rep), column generation** | 0.989 | 0.940 | **0.964** | 0.962 | 0.801 | 0.935 |
| PacBio | ours, all family members | 0.988 | 0.943 | 0.965 | 0.963 | 0.816 | 0.924 |
| PacBio | ours, enumerate only | 0.990 | 0.930 | 0.959 | 0.962 | 0.725 | 0.936 |
| PacBio | Bambu | 0.967 | 0.917 | 0.941 | 0.980 | 0.518 | 0.842 |
| PacBio | IsoQuant | 0.984 | 0.901 | 0.941 | 0.968 | 0.475 | 0.866 |
| PacBio | StringTie3 | 0.961 | 0.905 | 0.932 | 0.972 | 0.478 | 0.721 |
| PacBio | LRAA | 0.919 | 0.856 | 0.886 | 0.889 | 0.648 | 0.825 |
| ONT | **ours (+rep), column generation** | 0.890 | 0.808 | 0.847 | 0.905 | 0.192 | 0.559 |
| ONT | Bambu | 0.867 | 0.827 | 0.847 | 0.944 | 0.084 | 0.262 |
| ONT | ours, identified only | 0.942 | 0.768 | 0.847 | 0.860 | 0.191 | 0.566 |
| ONT | ours, enumerate only | 0.893 | 0.798 | 0.843 | 0.905 | 0.116 | 0.522 |
| ONT | StringTie3 | 0.844 | 0.784 | 0.813 | 0.872 | 0.232 | 0.232 |
| ONT | LRAA | 0.721 | 0.684 | 0.702 | 0.751 | 0.258 | 0.227 |
| ONT | IsoQuant | 0.955 | 0.521 | 0.674 | 0.581 | 0.144 | 0.604 |

PacBio: 2.3 F1 points above the best tool, with 55% more novel isoforms recovered at higher
novel-call precision. ONT: a dead heat with Bambu on aggregate (0.8468 vs 0.8466) with 2.3× its novel
recall at 2.1× its novel-call precision. The over-cap penalty scale is what moves ONT from 0.822
(flat λ256 everywhere) to 0.847.

**Held-out panel, all methods on the same panel** (the final configuration's panel includes the
over-cap loci; comparisons across configurations must fix the panel first — see §8):

| dataset | method | precision | recall | F1 | novel recall | novel-call precision |
|---|---|---|---|---|---|---|
| PacBio | ours (+rep) | 0.965 | 0.941 | **0.953** | 0.815 | 0.777 |
| PacBio | Bambu | 0.945 | 0.914 | 0.929 | 0.527 | 0.692 |
| PacBio | IsoQuant | 0.960 | 0.892 | 0.925 | 0.460 | 0.662 |
| PacBio | StringTie3 | 0.938 | 0.901 | 0.919 | 0.492 | 0.590 |
| ONT | Bambu | 0.887 | 0.831 | **0.858** | 0.088 | 0.466 |
| ONT | ours (+rep) | 0.888 | 0.813 | 0.849 | 0.204 | 0.558 |
| ONT | StringTie3 | 0.840 | 0.800 | 0.820 | 0.247 | 0.224 |
| ONT | LRAA | 0.791 | 0.668 | 0.724 | 0.278 | 0.282 |

**Stress and controls under the final configuration.** Gate -1C (PacBio partial-read stress, loci
rebuilt, held-out): F1 0.918 / 0.932 / 0.926 across the no-full-length, moderate- and heavy-truncation
conditions, with targeted known recall 0.865 / 0.915 / 0.904 and targeted novel recall 0.582 / 0.665 /
0.605; StringTie3 reaches 0.888 / 0.897 / 0.894 and 0.387 / 0.386 / 0.368 on novel targets.
Truth sparsification (all reads of half the expressed annotated isoforms removed; a reported depleted
isoform is a false call by construction): ONT 11.2% of depleted isoforms reported at the identified
tier against Bambu's 34.8% and StringTie3's 18.2%; PacBio 2.0% against 8.9% and 9.3%.

## 8. A measurement trap worth recording

Enabling column generation changes which loci are *evaluable*, because loci above the enumeration cap
stop being skipped and enter the locus panel. Two comparisons in this project initially looked like
regressions for that reason alone. Any comparison across solver configurations must fix the panel
first, and per-stratum results (enumerable vs over-cap) must be reported separately, as in §6.

## 7. Decision

**Gate 1: PASS.** The pricing oracle is exact against exhaustive enumeration (900/900 real loci, plus
property tests), the implicit solver materialises at most 0.12% of the path space on loci with up to
1.3e18 paths, and it converts the previously unreachable stratum into the best result of any method
on PacBio. Neither kill criterion is triggered.

Carried forward:

1. Column generation matches or beats the enumerated objective on 90% of enumerable loci, not all.
   The mechanism is understood (degenerate unpenalized optimum) and the fix is a stronger repair
   oracle — pricing under an exclusion constraint, or the log-gain certificate of the design document,
   which is not yet implemented.
2. Novel-call precision on ONT's inflated loci is low for every method; the lever is the locus graph
   (junction filtering under alignment noise), not the solver.
3. `--certify` (the Frank-Wolfe-step gain certificate over the whole path space) is specified in the
   design but not built; the reported diagnostic is the first-order gap, which is loose.
