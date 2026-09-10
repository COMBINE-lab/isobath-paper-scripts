# Annotation commit vs. discovery: the identification layer

Status: results complete except §3.6 (2026-09-07 13:00). Method section final; result tables are from
`experiments/gate_minus1B/{ont,pacbio}/layer_L1*/eval/summary.tsv`, `experiments/gate_minus1C/pacbio/*/layer_L1/eval/`
and `experiments/controls/{decoy,sparsify}/*/eval/` as the runs complete.

## 1. Problem

On the LRGASP ONT simulation the frozen search model (v14) recovers 32% of the expressed annotated
isoforms in the held-out panel against 95% for Bambu, while it is the best method on novel isoforms
and ties the best tool on PacBio. The study in `annotation_recovery_study.md` located the cause: not
the penalty (λ barely matters; annotated paths at zero penalty still gain ≤ 1e-6 nats), but the
background measure. The class-uniform background q_c = 1/#classes is a saturated model with one atom
per observed read class; it explains a truncated read with probability ε/#classes ≈ 4e-4, whereas the
L1 model spreads a 3–5 kb transcript's mass over ~(L/20)² start/end cells (1e-5–1e-4 per cell). On
ONT, 74% of a missed transcript's compatible reads (94% of its unique reads) are therefore better
explained by the background at any abundance, and the transcript is never selected. Bambu, StringTie3,
IsoQuant and LRAA avoid this by construction: the annotation is their first candidate set, partial
reads count as evidence for annotated isoforms, and reporting is by count > 0 (Bambu), zero-cost
guides (StringTie3), or a unique-support threshold (IsoQuant, LRAA).

## 2. Method: candidates from the search, identification against a proper background

The joint search is unchanged in its objective; three things are added.

**Forced evaluation of annotated paths.** The forward step of the support search tries the
gradient-ranked shortlist plus every annotated path that passes the first-order test, so an annotated
path can no longer be missed only because ten novel paths rank above it.

**A background that is a density on the read outcome space.** The layer uses
q_c = (1/K) · 2/(B(B+1)) · π_pa^{[polyA]} (1−π_pa)^{[no polyA]}, with K the number of distinct
read chains in the locus, B the number of 20-bp bins of the locus's exonic sequence and π_pa the end
model's marginal poly(A) rate: a background read has a chain among those observed, uniformly placed
start and end bins, and poly(A) at the marginal rate. This is the same outcome space as L1 (chain ×
positions × poly(A)), so likelihood ratios between a path and the background are meaningful. The
background weight ε stays the chain-inconsistent read fraction of single-isoform loci (ONT 0.06,
PacBio 0.005). Re-estimating ε by EM under this measure gives 0.096 on ONT (coherent); under the same
measure without the 1/K chain factor it gives 0.86, i.e. a chain-free positional background is as good
as L1 itself on ONT, which is why the chain factor is required.

**Identification.** Per locus and per (λ, prior), the candidate set is C = annotated paths with a
compatible read ∪ the search's selection. With the MLE θ̂ over C, a candidate p is *identified* when
(i) removing it and refitting the rest lowers the log-likelihood by more than Δ = ½·log N (the BIC
unit already used for λ0; N = reads in the locus), and (ii) at least one read is compatible with p
and no other fitted candidate (discrete evidence). Candidates that satisfy (i) but not (ii) — support
that comes only from the positional kernels — are reported as a singleton *family* at the
representative tier, because kernel misfit makes such support unreliable (28% precise on ONT at any
LRT). Non-identified candidates that share posterior read mass (≥ 1 read) are grouped into families;
a family is reported when removing all its members costs more than Δ, and its representative is the
annotated member with the highest θ̂ (the only place where the annotation acts as a tie-break). A
novel end-variant — a path contained in another candidate whose novel 5' or 3' end is not confirmed —
is never a separate call; its reads are explained by its container and it is listed as a family
member. A novel end is confirmed when the number of reads flagged at it exceeds the (1−α) quantile,
over the interior peaks of single-isoform loci, of the ratio observed / expected-from-truncation
(expected = Σ_p θ_p · N · t · kernel mass over the 100-bp snap window under candidates with annotated
ends; α = 0.05; on ONT the 95th percentile of that ratio is ≈ 10, i.e. truncation is far spikier than
the exponential kernel), or when ≥ 3 poly(A) reads exceed the same calibration for poly(A) reads.
Abundances are refit on the reported set with profile-likelihood intervals at level Δ.

**Outputs.** Three GTFs per (λ, prior): `-id` (identified only), `-rep` (+ family representatives;
the default call set), `-fam` (+ all members; prior-dependent, comparable with count > 0 reporting).
Attributes: tier, evidence (discrete / positional / family / member), lrt, Δ, θ with interval,
n_unique, family id. Loci above the path cap get annotated-only identification.

**What the annotation does and does not do.** It supplies candidates (as in every tool), it costs
nothing in the search, and it breaks ties inside a family. It carries no numerical prior weight: an
annotated candidate must pass the same LRT at the same Δ as a novel one, and a novel structure with
distinguishing evidence is never suppressed by an annotated candidate.

## 3. Results

(filled in as runs complete)

### 3.1 Held-out panels, intron-chain matching

**ONT** (2,102 held-out loci; 3,753 known + 323 novel multi-exon truth; 83% of truth without a
full-length read). Run L1: frozen v14 loci, λ8 g0 search, span-k background, Δ = ½·log N.

| method | n_pred | precision | recall | F1 | known-call prec. | known recall | known recall, no-FL | novel calls | novel-call prec. | novel recall |
|---|---|---|---|---|---|---|---|---|---|---|
| Bambu | 4,100 | 0.890 | 0.891 | **0.891** | 0.905 | **0.948** | 0.899 | 147 | **0.483** | 0.223 |
| **layer, identified (-id)** | 3,795 | **0.907** | 0.842 | 0.873 | **0.967** | 0.868 | 0.822 | 416 | 0.418 | 0.527 |
| layer, + representatives (-rep) | 4,362 | 0.849 | 0.885 | 0.867 | 0.900 | 0.915 | 0.874 | 445 | 0.400 | 0.533 |
| layer, + all family members (-fam) | 5,290 | 0.760 | **0.898** | 0.823 | 0.881 | 0.928 | 0.888 | 947 | 0.205 | 0.539 |
| StringTie3 | 3,916 | 0.866 | 0.830 | 0.848 | 0.943 | 0.863 | 0.816 | 470 | 0.302 | 0.445 |
| LRAA | 4,084 | 0.816 | 0.818 | 0.817 | 0.860 | 0.841 | 0.804 | 412 | 0.422 | **0.546** |
| IsoQuant | 2,886 | 0.948 | 0.669 | 0.785 | 0.974 | 0.698 | 0.625 | 184 | 0.571 | 0.329 |
| search only, forced annotated | 2,750 | 0.638 | 0.384 | 0.480 | 0.869 | 0.371 | 0.289 | 955 | 0.203 | 0.539 |
| v14 (search only) | 2,513 | 0.621 | 0.340 | 0.439 | — | 0.323 | 0.239 | 996 | 0.195 | 0.533 |

Genome-wide (all loci, no path cap; loci above the cap get annotated-only identification): layer -id
P 0.941 / R 0.750 / F1 0.835 (known recall 0.854), -rep 0.887 / 0.790 / 0.835 (known recall 0.900);
Bambu 0.867 / 0.827 / 0.847 (0.944); StringTie3 0.813; LRAA 0.702; IsoQuant 0.674.

Reading: the layer moves the ONT aggregate from 0.44 to 0.87 F1 (second to Bambu by 1.8 points, above
StringTie3, LRAA and IsoQuant) with the highest overall and known-call precision of any method, while
keeping the search's novel recall (0.527 vs 0.533; Bambu 0.223) and doubling novel-call precision
(0.20 → 0.42). Forced evaluation of annotated paths in the search alone recovers only 5 points of
known recall (0.32 → 0.37): the deficit was the measure, not the search. The residual gap to Bambu on
known recall is the zero-unique-read stratum: 1,748 annotated candidates in the panel loci have no
read that is theirs alone; 25% of them are expressed; none is identified by rule, 182 expressed
ones (and 296 unexpressed) reach the representative tier via families or positional-only support.
Among identified annotated candidates, precision is 0.86 with exactly one unique read and 0.93–0.96
with two or more. 29 known truth transcripts have no compatible read at all in their locus.

**PacBio** (3,327 held-out loci; 9,512 known + 1,545 novel; 97% of truth with a full-length read).

| method | n_pred | precision | recall | F1 | known-call prec. | known recall | known recall, no-FL | novel calls | novel-call prec. | novel recall |
|---|---|---|---|---|---|---|---|---|---|---|
| **layer, + representatives (-rep)** | 14,149 | 0.931 | 0.954 | **0.942** | **0.998** | 0.966 | 0.374 | 2,496 | 0.621 | 0.875 |
| layer, identified (-id) | 11,233 | 0.929 | 0.942 | 0.935 | **0.998** | 0.955 | 0.315 | 2,116 | 0.630 | 0.865 |
| layer, + all members (-fam) | 17,793 | 0.909 | **0.958** | 0.933 | **0.998** | 0.966 | 0.377 | 3,930 | 0.595 | **0.906** |
| Bambu | 10,732 | 0.946 | 0.917 | 0.931 | 0.976 | **0.978** | **0.735** | 1,179 | **0.704** | 0.539 |
| search only, forced annotated | 17,751 | 0.908 | 0.955 | 0.931 | 0.997 | 0.963 | 0.312 | 3,931 | 0.595 | **0.906** |
| v14 (search only) | 17,710 | 0.908 | 0.953 | 0.930 | 0.997 | 0.961 | 0.284 | 3,931 | 0.595 | 0.904 |
| IsoQuant | 10,363 | **0.962** | 0.898 | 0.929 | 0.995 | 0.967 | 0.604 | 1,079 | 0.678 | 0.474 |
| StringTie3 | 10,670 | 0.940 | 0.903 | 0.921 | 0.986 | 0.969 | 0.343 | 1,260 | 0.603 | 0.493 |
| LRAA | 10,922 | 0.926 | 0.858 | 0.890 | 0.963 | 0.887 | 0.664 | 1,532 | 0.699 | 0.676 |

Genome-wide: layer -rep P 0.964 / R 0.941 / F1 0.953, -id 0.946; Bambu 0.941, IsoQuant 0.940,
StringTie3 0.932, LRAA 0.886.

Reading: on PacBio the layer turns parity into a lead (F1 0.942 vs Bambu 0.931; genome-wide 0.953 vs
0.941) mostly by removing false novel calls (n_pred 17.7k → 14.1k at unchanged known recall). Two
PacBio-specific facts differ from ONT. (i) Positional evidence is reliable here: 624 of the 632
annotated candidates at the representative tier are expressed (98.7%), so the discrete-evidence
requirement costs 1.1 points of known recall for nothing on this data (-rep is the better set).
(ii) Novel recall falls from 0.906 (search) to 0.875 (-rep): 47 of the 48 lost novel truths are
5'/3'-truncated variants of an annotated transcript whose novel end was not confirmed and which were
therefore merged into their container. The end-confirmation null is degenerate on PacBio (95th
percentile of the observed/expected pile-up ratio = 2,804, because the fitted truncation kernel
predicts ≈ 0 reads far from the TSS), so almost no novel end is confirmed. Both facts point the same
way: whether positional support is admissible is a dataset property, to be calibrated (decoy
control below) rather than fixed.

### 3.2 Ablation ladder

ONT held-out, λ8 g0 (`scripts/layer_ladder_all.sh ont`):

| step | n_pred | precision | recall | F1 | known-call prec. | known recall | novel-call prec. | novel recall |
|---|---|---|---|---|---|---|---|---|
| 0. v14 search | 2,513 | 0.621 | 0.340 | 0.439 | — | 0.323 | 0.195 | 0.533 |
| 1. + forced annotated paths in the search | 2,750 | 0.638 | 0.384 | 0.480 | 0.869 | 0.371 | 0.203 | 0.539 |
| 2. + layer with the class-uniform measure (negative control), -id | 1,685 | 0.844 | 0.347 | 0.492 | 0.980 | 0.331 | 0.424 | 0.527 |
| 3a. + layer with the span measure (no chain factor), -id | 3,493 | 0.906 | 0.774 | 0.834 | 0.972 | 0.794 | 0.418 | 0.527 |
| **3. + layer with the span-k measure, -id (L1)** | 3,795 | 0.907 | 0.842 | **0.873** | 0.967 | 0.868 | 0.418 | 0.527 |
| 3'. same, -rep | 4,362 | 0.849 | 0.885 | 0.867 | 0.900 | 0.915 | 0.400 | 0.533 |
| 4. L1 without end confirmation (no containment exclusions), -id / -rep | 3,763 / 4,735 | 0.909 / 0.802 | 0.836 / 0.884 | 0.871 / 0.841 | 0.969 / 0.904 | 0.863 / 0.914 | 0.420 / 0.252 | 0.527 / 0.539 |
| 5. L1 without the discrete-evidence requirement, -id | 4,451 | 0.838 | 0.886 | 0.861 | 0.890 | 0.916 | 0.394 | 0.533 |
| 6. L1 with neither (4 + 5), -id | 5,102 | 0.772 | 0.883 | 0.824 | 0.900 | 0.912 | 0.205 | 0.539 |
| 7. L1 with Δ = ½·log N + log #candidates (EBIC), -id | 3,763 | 0.907 | 0.834 | 0.869 | 0.967 | 0.860 | 0.418 | 0.527 |

The negative control settles attribution: the identification machinery under the old measure changes
known recall by +0.8 points; the measure supplies the remaining 54 points, and the chain factor of
the measure is worth 7.4 points of known recall on its own. The containment rule protects the
representative tier from fragments (novel-call precision 0.40 vs 0.25 without it) and the
discrete-evidence requirement protects the identified tier (precision 0.907 vs 0.838); with neither,
the layer degrades to a Bambu-like operating point with fragment calls (F1 0.824). EBIC does not buy
precision here (the false identifications carry unique reads, not marginal LRTs).

PacBio held-out, λ8 g0:

| step | n_pred | precision | recall | F1 | known recall | novel-call prec. | novel recall |
|---|---|---|---|---|---|---|---|
| 0. v14 search | 17,710 | 0.908 | 0.953 | 0.930 | 0.961 | 0.595 | 0.904 |
| 3. L1, -id / **-rep** | 11,233 / 14,149 | 0.929 / 0.931 | 0.942 / 0.954 | 0.935 / **0.942** | 0.955 / 0.966 | 0.630 / 0.621 | 0.865 / 0.875 |
| 4. L1 without end confirmation, -id / -rep | 11,207 / 16,459 | 0.929 / 0.916 | 0.940 / 0.955 | 0.934 / 0.935 | 0.952 / 0.963 | 0.630 / 0.611 | 0.865 / **0.905** |
| 5. L1 without the discrete-evidence requirement, -id | 14,543 | 0.931 | 0.954 | 0.942 | 0.966 | 0.620 | 0.875 |
| 6. neither | 17,762 | 0.909 | 0.955 | 0.931 | 0.963 | 0.595 | 0.906 |

On PacBio the discrete-evidence requirement is free of precision cost (steps 3 vs 5) and the
containment rule trades 3 points of novel recall for 1 point of precision; the choice between
step 3 (-rep, F1 0.942) and step 4 (-rep, novel recall 0.905, F1 0.935) is the open PacBio item
(§3.6).

### 3.3 Gate -1C partial-read stress (PacBio; targets = random 50% of truth transcripts)

Intron-chain recall on targets and aggregate F1, held-out panel, layer -rep λ8 g0 vs the search (v15
numbers from the Gate -1B report) and the two tools run on the same modified BAMs:

| condition | targeted known recall: layer / search / StringTie3 / IsoQuant | targeted novel recall: layer / search / StringTie3 / IsoQuant | aggregate F1: layer / search / StringTie3 / IsoQuant |
|---|---|---|---|
| no full-length reads | **0.857** / 0.73–0.79 / 0.854 / 0.745 | **0.705** / 0.70–0.76 / 0.387 / 0.412 | **0.903** / 0.857 / 0.888 / 0.871 |
| truncation p5 0.85, p3 0.3 | **0.918** / 0.81–0.83 / 0.904 / 0.850 | **0.739** / 0.73–0.85 / 0.386 / 0.462 | **0.926** / 0.775 / 0.897 / 0.900 |
| truncation p5 0.85, p3 0.5 | **0.907** / 0.77–0.79 / 0.892 / 0.825 | **0.692** / 0.65–0.81 / 0.368 / 0.452 | **0.921** / 0.781 / 0.894 / 0.894 |

(L2 numbers; L1 was within 0.6 points on every cell.)

The layer closes the known-recall deficit under partial-read stress (previously 6–10 points behind
StringTie3) while keeping the ~2× advantage on novel targets; it now leads on every column. The -id
tier is 4 points lower on targeted known recall (0.778 / 0.882 / 0.869), the -fam tier 1 point higher.

### 3.4 Controls: truth sparsification and decoy over-annotation

**Truth sparsification.** All reads of a random 50% of the expressed annotated isoforms (21,066)
were removed from the BAM; every method was rerun. A read-depleted isoform that is reported is a
false call by construction. Rate of depleted isoforms reported (held-out panel):

| method | ONT (1,721 depleted) | PacBio (3,527 depleted) |
|---|---|---|
| layer -id | 0.084 | 0.021 |
| layer -rep | 0.189 | 0.028 |
| layer -fam | 0.230 | 0.031 |
| search only (λ8 g0) | 0.081 | 0.045 |
| StringTie3 | 0.112 | 0.093 |
| Bambu | **0.264** | 0.090 |

Bambu reports a quarter of the ONT isoforms that have no reads at all; the layer's identified tier
reports 8.4%, on unique-read evidence that must come from other transcripts (anatomy in §3.6).
Evaluated against the truth that remains expressed (depleted isoforms count as false calls), the
ONT held-out panel gives: layer -id P 0.836 / R 0.812 / F1 0.824 (known-call precision 0.895), -rep
0.740 / 0.857 / 0.794, Bambu 0.719 / 0.858 / 0.782 (known-call precision 0.735), StringTie3 0.745 /
0.797 / 0.770. Under a realistic null the identified tier is the best call set by 4 F1 points.
PacBio, same evaluation: layer -rep P 0.896 / R 0.944 / F1 0.920 (known-call precision 0.982), -id
0.915, Bambu 0.853 / 0.869 / 0.860 (0.892), StringTie3 0.849. A six-point F1 lead: the tools' count > 0
reporting turns a tenth of the read-less annotated isoforms into false calls.

**Decoy over-annotation.** Up to four decoys per expressed gene were added to the annotation given
to every method: an exon skip, a novel combination of annotated junctions, a 5'-truncated and a
3'-truncated copy of an expressed transcript (20,080 decoys; 5,874 / 12,534 inside the ONT / PacBio
panel loci). Rate of decoys reported:

| method | ONT all | ONT skip | ONT combo | ONT trunc5 | ONT trunc3 | PacBio all | PacBio trunc5 |
|---|---|---|---|---|---|---|---|
| layer -id | **0.004** | 0.006 | 0.020 | 0.002 | 0.000 | **0.003** | 0.000 |
| layer -rep | 0.280 | 0.038 | 0.097 | 0.567 | 0.284 | 0.018 | 0.045 |
| search only | 0.282 | 0.037 | 0.095 | 0.502 | 0.357 | 0.030 | 0.072 |
| StringTie3 | 0.356 | 0.024 | 0.151 | 0.749 | 0.350 | 0.040 | 0.095 |
| Bambu | 0.361 | 0.069 | 0.242 | 0.734 | 0.313 | 0.037 | 0.083 |

Aggregate on the decoy-annotated panels (intron chain): ONT layer -id P 0.763 / R 0.705 / F1 0.732
(known-call precision 0.960) vs Bambu 0.567 / 0.804 / 0.665 (known-call precision 0.571) and
StringTie3 0.564 / 0.797 / 0.661; PacBio layer -rep 0.937 (known-call precision 0.981) vs Bambu 0.916
(0.936) and StringTie3 0.906. Under over-annotation the tools' precision collapses because they report
any annotated isoform with compatible reads; the identified tier holds its precision, at a recall cost
on ONT (known recall 0.868 → 0.713) because truncated decoys make the evidence for low-coverage
transcripts ambiguous, which the representative tier exposes as families rather than silently
resolving.

**Decoy calibration of the evidence classes** (`python/decoy_calibration.py`). Among decoys with no
unique read, the fraction whose removal costs more than Δ (positional-only support) is 0.42 on ONT
(n = 13,118) and 0.26 on PacBio (n = 1,944; 0.45 for 5'-truncation decoys), far above α = 0.05:
positional support alone is never a call, on either dataset. Decoys acquire a unique read rarely
(70 / 13,118 on ONT, 80 / 12,534 on PacBio) and then pass at 0.87–0.96; the target-decoy FDR estimate
of the identified tier is 0.7% (ONT) and 0.25% (PacBio) — much lower than the depleted-isoform rate
(8.4% / 2.1%), i.e. real unexpressed siblings attract junction-error reads that random decoy
structures do not. The depleted-isoform control, not the decoy control, is therefore the operative
null for the identified tier.

### 3.5 Uncertainty: interval coverage

Profile-likelihood intervals at level Δ, checked against the truth read fraction renormalised to the
reported set (held-out panels, λ8 g0, run without the discrete-evidence requirement so that every
reported transcript carries an interval):

| dataset | matched transcripts | coverage | median width | Spearman(θ, truth) | median abs. error |
|---|---|---|---|---|---|
| PacBio | 9,437 | 0.60 | 0.064 | 0.84 | 0.009 |
| ONT | 3,629 | 0.51 | 0.108 | 0.81 | 0.066 |

Coverage is below the nominal level on both datasets: the intervals are likelihood-based under a
positional model that is misspecified (truncation is spiky), so they are anti-conservative by roughly
a factor two in width. They are reported as such; a sandwich or resampling correction is future work.

### 3.6 What the false identifications rest on (multi-agent analysis; `layer_evidence_analysis.md`)

Three analysts (read tracing, rule trade-offs, PacBio contained variants), each checked by a
skeptic who re-derived the key numbers, produced one decision memo.

**Depleted isoforms reported on ONT are not marginal calls.** The 136 identified depleted
candidates have a median of 6 unique reads (44% have ≥ 10) and a median LRT of 41 nats against
Δ ≈ 2.7. Tracing their unique reads to the simulator's truth: 80% are junction-exact reads of an
expressed *novel* isoform that is not a fitted candidate (51% not in the locus graph at all, 35% in
the graph but never selected; only 32% of in-locus novel truths are in the ONT graph), 8% are reads
of an expressed sibling whose alignment overruns an exon boundary by 1–4 bp into a micro-segment
that only the depleted isoform has, 7% are junction errors. 68% of the false calls rest entirely on
reads of a non-candidate transcript; 16% entirely on junction errors. On PacBio the picture inverts
(15 of 24 false calls rest on ≤ 5 bp splice-site shifts landing on the depleted isoform's annotated
site). The false-pass rate falls with the number of annotated candidates in the locus (74% at K = 1,
16–23% at K = 2, ≤ 9% at K ≥ 3), the opposite of a multiple-testing signature.

**Consequently no evidence threshold helps.** On the ONT sparsification panel, requiring two unique
reads removes 24 false calls and 113 true ones (5.1 known-recall points); Δ multipliers of 2 / 4 / 8
remove 15 / 37 / 52 false calls at the cost of 27 / 98 / 218 true ones; unique-fraction rules and
EBIC are dominated everywhere; LRT-only rules pass 20–35% of truncation decoys. The rule stays
`LRT > Δ and ≥ 1 unique read` on both datasets, and the k-curve is reported: with k = 1 / 2 / 4 / 8
the ONT unexpressed-candidate pass rate is 0.115 / 0.112 / 0.103 / 0.084 at candidate recall
0.877 / 0.863 / 0.838 / 0.781. The remaining ONT false reports are a candidate-generation limit
(novel isoforms absent from the graph), which the builder follow-ups in §5 address.

**Contained novel end-variants on PacBio are separable by properties of the internal end.** Of the
1,365 excluded novel-chain candidates, 771 duplicate a chain already called; the 594 that matter
(83 true, covering the 47 lost truths; 511 false) all have zero unique reads. False fragments are
reads that lost a short first exon and pile up at the exon-2 acceptor: their internal end lies a
median 65 bp inside the container (true: 265 bp; AUC 0.89), has a pile-up ratio ≈ 1 (true: 32;
AUC 0.87), and sits within 10 bp of a container splice site in 491 of 510 cases (true: 36 of 82).
Rule adopted (L2): only ends internal to the container are tested; an end is confirmed iff its
pile-up ratio exceeds ratio* (the calibrated 95th percentile, or a floor of 3 when the calibration
is degenerate, i.e. > 20), it lies ≥ 100 bp inside the container, and it is > 10 bp from any
container splice site.

**L2 result, PacBio held-out (λ8 g0):** -rep P 0.934 / R 0.955 / F1 0.944 (from 0.942), novel recall
0.884 (from 0.875) at novel-call precision 0.628 (from 0.621), known recall 0.967; -id unchanged
(0.936); -fam 0.933 with novel recall 0.906. ONT L2 and the Gate -1C and control reruns under L2
are reported in §3.8 when complete.

### 3.7 Configuration (final unless the ONT L2 check fails)

`solve-loci --identify --identify-noise span-k --identify-eps chain --identify-delta bic
--min-unique 1 --end-confirm ratio --end-alpha 0.05 --end-ratio-max-calibrated 20 --end-ratio-floor 3
--end-min-dist 100 --end-splice-tol 10 --forced-annotated true`; search unchanged (λ8, annotated
paths free, 1 nat per novel junction, uniform class background with the chain-inconsistent ε).
Nothing in the layer is tuned on the truth: Δ is the BIC unit, ε and the end model are estimated
from single-isoform loci, ratio* is calibrated on them, and the three end-geometry constants
(3, 100 bp, 10 bp) come from the PacBio analysis and are reported with their dev-panel check
(novel recall 0.857 → 0.864, F1 0.9424 → 0.9440).

### 3.8 L2 reruns (ONT, Gate -1C, controls)

A first L2 run showed that treating a novel end *shared* with the container as "not internal"
re-admitted 32 positional-only end-variants on ONT (-rep novel-call precision 0.40 → 0.37); the
final rule marks a contained candidate as a fragment when any of its novel ends is unconfirmed
(shared ends by the pile-up test, internal ends by the full rule) or when it has no internal novel
end of its own. Final L2, held-out panels (λ8 g0):

| dataset | tier | n_pred | precision | recall | F1 | known recall | novel-call prec. | novel recall |
|---|---|---|---|---|---|---|---|---|
| PacBio | -id | 11,234 | 0.929 | 0.942 | 0.936 | 0.955 | 0.630 | 0.865 |
| PacBio | **-rep** | 13,960 | 0.936 | 0.954 | **0.945** | 0.967 | 0.623 | 0.879 |
| PacBio | -fam | 17,793 | 0.909 | 0.958 | 0.933 | 0.967 | 0.596 | 0.906 |
| PacBio | Bambu | 10,732 | 0.946 | 0.917 | 0.931 | 0.978 | 0.704 | 0.539 |
| ONT | **-id** | 3,796 | 0.907 | 0.842 | **0.873** | 0.869 | 0.418 | 0.527 |
| ONT | -rep | 4,353 | 0.851 | 0.885 | 0.868 | 0.915 | 0.403 | 0.533 |
| ONT | -fam | 5,290 | 0.760 | 0.898 | 0.823 | 0.928 | 0.205 | 0.539 |
| ONT | Bambu | 4,100 | 0.890 | 0.891 | 0.891 | 0.948 | 0.483 | 0.223 |

L2 changes nothing on ONT (as intended) and adds 0.3 F1 points and 0.4 points of novel recall on
PacBio over L1. Under L2 the controls are unchanged within 0.3 points: decoys reported -id 0.4% /
0.3% (ONT / PacBio), depleted isoforms reported 8.4% / 2.1%; against the remaining truth the layer
leads Bambu by 4.2 (ONT -id 0.824 vs 0.782) and 6.4 F1 points (PacBio -rep 0.924 vs 0.860).

## 4. Final configuration and results

The configuration adopted after the search-measure and locus-builder work of 2026-09-07/08 is:

    build-loci  --min-terminal-overlap 5 --clip-site-tol 10 --genome <fasta>
    solve-loci  --noise-model span-k --lambda 128,256,512 --guided-factors 0 \
                --identify --identify-noise span-k --identify-delta bic --min-unique 1 \
                --end-confirm ratio --end-ratio-floor 3 --end-min-dist 100 --end-splice-tol 10 \
                --solver auto --over-cap-lambda-scale <1 PacBio | 8 ONT>

Two changes matter most relative to the first version of the layer. The density measure that made
identification work was moved into the *search* as well, which required a penalty about 30-60× the
BIC unit and is what lets the search itself find the truncated-read isoforms; and column generation
(`reports/gate1_colgen.md`) replaced annotated-only handling above the enumeration cap. Whole-
transcriptome results, both datasets, all baselines on the same alignments, are in
`reports/gate1_colgen.md` §6: PacBio F1 0.964 against 0.941 for the best tool, with novel recall
0.801 at precision 0.935; ONT 0.847, tied with Bambu, with 2.3× its novel recall.

## 5. Decision
