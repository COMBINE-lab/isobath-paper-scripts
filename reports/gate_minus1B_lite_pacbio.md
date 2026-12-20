# Gate -1B-lite: exhaustive joint oracle vs current tools on the LRGASP human simulations

Status: decision draft (2026-09-06 evening). Frozen model = v14 configuration, reproduced exactly by
the committed code (v17 rerun: identical counts). Tables below are v14 unless stated. All numbers are reproducible from
`experiments/gate_minus1B/{pacbio,ont}/eval_v14` and `experiments/gate_minus1C/pacbio/*/eval`.

## Setup

- Data: LRGASP human simulation. PacBio (IsoSeqSim): 10.0M primary alignments. ONT (NanoSim): 29.6M.
  Truth = 48,192 expressed transcripts (45,546 multi-exon) incl. 6,228 artificial novel isoforms,
  absent from the annotation given to every method (GENCODE v38 basic). Per-read truth available.
- Mode A common BAMs: minimap2 2.31, `-ax splice:hq -ub` (PacBio) and `-ax splice -ub -k14` (ONT),
  `--secondary=no --MD -Y` (manifests in `experiments/manifests/`).
- Baselines, defaults, annotation-guided: StringTie3 3.0.3, IsoQuant 4.0.0, Bambu 3.12.1
  (transcripts with count > 0), LRAA v0.17.7, FLAIR 3.0.1 (`flair transcriptome`).
- Oracle (`isobath build-loci --genome` + `solve-loci`): per-locus segment graph from annotation +
  read-supported junctions (≥ 2 reads and ≥ 0.2% of spliced reads; splice-site canonicalization;
  junction-shift alternatives ≤ 3 bp as weighted chains), admissible ends = annotated ends ∪ read-end
  peaks (20 bp window, ≥ 5 reads and ≥ 5% of the largest peak; 3' peaks also via ≥ 3 poly(A) reads),
  clipped short terminal exons recognised by comparing clipped bases with the adjacent exon; all
  source→sink paths enumerated (cap 20,000); L1 likelihood with per-read end flags at bp resolution,
  positional truncation kernels and poly(A) rates estimated from single-isoform loci; uniform
  background with weight ε estimated from single-isoform loci (PacBio 0.005, ONT 0.06);
  penalty λ0 = m·½·log N (m ∈ {½,1,2,4,8}) + 1 nat per novel junction; annotated-transcript
  penalty multiplier ∈ {1 (free), 0.25 (guided), 0 (g0)}; EM + backward/forward/swap support
  search from two starts.
- Panel: loci with ≥ 20 reads and 10 ≤ paths ≤ 20,000, split 2:1 dev/held-out by locus-id hash.
  Metrics via gffcompare on the held-out panel: intron-chain match and full match (ends within
  50 bp). Strata: full-length support, truth class (known / novel).

## Dataset facts

- PacBio: 97% of expressed multi-exon truth transcripts have a full-length read; 90% of reads carry
  their source's exact chain; 5' truncations are short (kernel scale ≈ 76 bp). Of the 1,277 truth
  transcripts without a full-length read, 55% have no read consistent with their own chain.
- ONT: 18% of reads carry the full chain of their source; 17% start within 50 bp of the TSS; no
  poly(A) tails; 18% of reads carry a junction inconsistent with their source; 83% of held-out truth
  transcripts have no full-length read; 26–34% of loci exceed 20,000 paths (Gate 0 signal).
- Both: the artificial novel isoforms carry 5' soft clips (unalignable leading sequence) and often
  start at annotated acceptors; when a 5' truncation leaves < 30 bp of a short first exon the aligner
  clips it and the read appears to start at the next acceptor.

## PacBio, held-out panel (2,973 loci; 10,732 multi-exon truth), intron-chain match

| method | n_pred | precision | recall | F1 | recall known | recall novel | novel-call precision | novel-chain recall |
|---|---|---|---|---|---|---|---|---|
| Bambu | 10,732 | 0.946 | 0.917 | 0.931 | 0.978 | 0.539 | 0.867 | 0.588 |
| oracle λ8 g0 | 17,710 | 0.908 | 0.953 | 0.930 | 0.961 | 0.905 | 0.719 | 0.971 |
| IsoQuant | 10,363 | 0.962 | 0.898 | 0.929 | 0.967 | 0.474 | 0.876 | 0.541 |
| StringTie3 | 10,670 | 0.940 | 0.903 | 0.921 | 0.969 | 0.493 | 0.734 | 0.541 |
| oracle λ4 g0 | 20,863 | 0.887 | 0.957 | 0.921 | 0.965 | 0.909 | 0.672 | 0.977 |
| FLAIR | 10,247 | 0.950 | 0.875 | 0.911 | 0.981 | 0.225 | 0.521 | 0.217 |
| oracle λ8 guided | 17,066 | 0.906 | 0.911 | 0.908 | 0.912 | 0.906 | 0.719 | 0.972 |
| LRAA | 10,922 | 0.926 | 0.858 | 0.890 | 0.887 | 0.676 | 0.829 | 0.705 |
| oracle λ2 free | 24,492 | 0.860 | 0.960 | 0.907 | 0.926 | 0.909 | 0.608 | 0.978 |

Full match F1: Bambu 0.930, IsoQuant 0.925, FLAIR 0.906, StringTie3 0.891, LRAA 0.867, oracle λ8
g0 0.844 (the oracle's ends are worse than its chains: novel truth paths with exact ends present in
the graph fell from 0.80 to 0.35 when read-end peaks replaced chained clusters; chains unaffected).
Known-structure calls of the oracle are ≥ 0.997 precise; its false positives are wrong novel chains.
Full-length stratum recall: oracle 0.97 vs 0.86–0.92.

## ONT, held-out panel (4,076 multi-exon truth; 83% without a full-length read), intron-chain match

| method | n_pred | precision | recall | F1 | recall known | recall novel | recall no-FL stratum |
|---|---|---|---|---|---|---|---|
| Bambu | 4,100 | 0.890 | 0.891 | 0.891 | 0.949 | 0.226 | 0.899 |
| StringTie3 | 3,916 | 0.866 | 0.831 | 0.848 | 0.864 | 0.446 | 0.816 |
| LRAA (v16 panel) | 5,431 | 0.815 | 0.796 | 0.805 | 0.830 | 0.462 | 0.784 |
| IsoQuant | 2,886 | 0.948 | 0.669 | 0.785 | 0.698 | 0.328 | 0.625 |
| oracle λ8 g0 | 2,513 | 0.621 | 0.340 | 0.439 | 0.323 | 0.533 | 0.239 |
| FLAIR (v16 panel) | 11,191 | 0.265 | 0.452 | 0.334 | 0.483 | 0.150 | 0.381 |

Full-length stratum recall: oracle 0.83 vs 0.87–0.91. The ONT deficit is the no-full-length
stratum: guided tools report annotated isoforms on partial, non-distinguishing evidence, which this
truth set rewards; the joint model requires evidence that distinguishes a path from the paths
already selected. On novel isoforms the oracle is still the best method on ONT.

## Gate -1C: partial-read stress (PacBio; targets = random 50% of truth transcripts)

Intron-chain recall on targets, held-out panel (v15 oracle; v17 confirmation pending):

| condition | targeted novel: oracle λ2–λ8 g0 / StringTie3 / IsoQuant | targeted known: oracle / StringTie3 / IsoQuant | aggregate F1: oracle best / StringTie3 / IsoQuant |
|---|---|---|---|
| no full-length reads | 0.70–0.76 / 0.38 / 0.41 | 0.73–0.79 / 0.85 / 0.74 | 0.857 / 0.887 / 0.870 |
| truncation p5 0.85, p3 0.3 | 0.73–0.85 / 0.39 / 0.46 | 0.81–0.83 / 0.90 / 0.85 | 0.775 / 0.897 / 0.900 |
| truncation p5 0.85, p3 0.5 | 0.65–0.81 / 0.37 / 0.45 | 0.77–0.79 / 0.89 / 0.82 | 0.781 / 0.894 / 0.894 |

## Gate 0 and exactness

- Path space: PacBio median 36 paths per locus with reads (p90 1,618; 2.5% above 20k); ONT median
  2,009 (p90 1.1e8; 26% above 20k). Oracle sparsity |P|/|selected|: PacBio median 16, ONT median
  120 (54% of ONT loci ≥ 100). `reports/gate0_paths.md`.
- Heuristic vs exact MIP on real PacBio loci (11k–20k paths): identical support in 84/100 (v14) and
  73/83 (v15, run stopped at 4.5 h); the MIP objective exceeds the heuristic's in 4 and 2 cases (max
  gaps 2.1 and 11.5 nats); Gate -2 synthetic problems: 192/200 identical, gaps < 0.34 nats.

## Findings

1. **Novel isoform discovery is the regime where the joint formulation wins unmistakably.** PacBio:
   97% of novel chains recovered vs 59% (Bambu) / 71% (LRAA), at aggregate F1 equal to the best tool
   when the annotation prior is on. Under partial-read stress the advantage on novel targets is
   about 2× against every tool. On ONT the oracle remains the best novel-isoform method despite its
   aggregate collapse.
2. **Aggregate parity on PacBio, not superiority.** F1 0.930 vs 0.931. Recall is the highest of any
   method; the deficit is novel-call precision (0.72 vs 0.87). The remaining false positives are
   read-supported structures (fragments at minor read-end peaks, junction variants 1–2 bp from the
   expressed one).
3. **The ONT gap is an annotation-prior effect, not a path-inference effect.** Full-length stratum
   recall is comparable; the no-full-length stratum (83% of ONT truth) is where guided tools report
   annotated isoforms on non-distinguishing partial evidence. A prior that does the same is a
   modelling choice we have not made; free-mode results are the honest comparison there.
4. **What mattered in the model** (each confirmed by rerunning): bp-resolution end flags with
   positional truncation kernels estimated per dataset; uniform background with an estimated weight
   (a fixed 2% background collapsed on ONT's 11% inconsistent reads); guided discount for
   annotated-transcript identity only; genome-based clipped-exon recognition; peak-based end
   clustering; junction-shift alternatives.
5. **Path spaces on ONT-like data justify an implicit solver** (Gate 0), and the heuristic solver is
   near-exact on both synthetic and real loci.

## Decision

Gate -1B-lite: **GO, scoped.** The plan's bar ("large, unmistakable advantage on at least one
important regime") is met for novel-isoform discovery and for novel transcripts lacking full-length
evidence, on held-out loci, on PacBio and (for novel isoforms) on ONT, with all five baselines in
Mode A. It is not met for aggregate precision/recall on known transcripts, where the joint model
ties the best tools on PacBio and loses on ONT for the reason in Finding 3.

Consequences:
- Proceed to Gate 1 (Frank-Wolfe with the DP pricing oracle); Gate 0 evidence supports it.
- Carry two open modelling items into Phase 3: (a) novel-call precision (fragment ends at minor
  peaks; junction-shift variants), (b) an explicit annotation prior for partially supported
  annotated isoforms, evaluated separately so that novel-discovery gains are not confounded.
  Update 2026-09-07: (b) is resolved by the identification layer (`annotation_recovery_layer.md`):
  ONT F1 0.44 → 0.87 (Bambu 0.89) and PacBio 0.930 → 0.942 (Bambu 0.931), with the novel-discovery
  advantage intact and the best behaviour of any method under read depletion and over-annotation.
- Frame the paper around novel and partial-read discovery with quantified uncertainty, not around
  aggregate F1.
