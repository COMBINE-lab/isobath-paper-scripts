# Abundance accuracy: the quantification half of the model

Status: first full evaluation (2026-09-08). Tool: `python/eval_quant.py`; numbers from
`experiments/gate_minus1B/{ont,pacbio}/quant_FIN.tsv`; configuration as in `gate1_colgen.md` §7.

## Why this is one measurement and not two

The model estimates structures and abundances jointly: `θ` is the mixture weight of each transcript
in the locus, fitted by the same EM that decides which transcripts exist, and reported with a
profile-likelihood interval. A tool that identifies few transcripts can look accurate on the ones it
does report, so abundance is reported in two views:

* **matched** — transcripts whose intron chain matches an expressed truth transcript. Accuracy where
  the method commits; the number of transcripts is shown because it is what makes this view easy.
* **expressed** — every expressed multi-exon truth transcript, with zero for those the method never
  reported. This is the joint identification-and-quantification metric, and it is the one that
  matters for the claim the project makes.

Truth is the simulator's per-read assignment (9.8M PacBio, 29.3M ONT reads over 45,546 / 45,303
expressed multi-exon transcripts). Every method's own abundance column is converted to TPM-like
relative units: our `θ` × locus reads × (1−ε), Bambu and IsoQuant counts, StringTie3 TPM, LRAA TPM.

## PacBio

| method | view | n | Spearman | Pearson (log) | MARD | median abs log2FC | within 2-fold |
|---|---|---|---|---|---|---|---|
| **ours** | matched | 42,834 | 0.973 | 0.986 | **0.050** | **0.026** | 0.958 |
| Bambu | matched | 41,750 | 0.967 | 0.965 | 0.060 | 0.055 | 0.954 |
| IsoQuant | matched | 38,062 | **0.982** | 0.984 | 0.145 | 0.394 | **0.982** |
| StringTie3 | matched | 41,220 | 0.967 | 0.973 | 0.089 | 0.154 | 0.951 |
| LRAA | matched | 38,978 | 0.920 | 0.915 | 0.167 | 0.339 | 0.904 |
| **ours** | expressed | 45,546 | **0.871** | **0.916** | **0.107** | — | — |
| LRAA | expressed | 45,546 | 0.742 | 0.793 | 0.287 | — | — |
| Bambu | expressed | 45,546 | 0.712 | 0.778 | 0.139 | — | — |
| StringTie3 | expressed | 45,546 | 0.694 | 0.772 | 0.175 | — | — |
| IsoQuant | expressed | 45,546 | 0.447 | 0.589 | 0.286 | — | — |

On the transcripts it commits to, the model's abundances are the most accurate of any method by
absolute error: half the deviation of Bambu's and a sixth of IsoQuant's median fold error, with 96%
of transcripts within two-fold. IsoQuant's rank correlation is marginally higher on its own matched
set, but its estimates carry a systematic scale error (median 1.31-fold) and it reports 4,772 fewer
transcripts. On the joint metric the lead is large: Spearman 0.871 against 0.742 for the next method,
because identification recall and abundance accuracy compound.

## ONT

| method | view | n | Spearman | Pearson (log) | MARD | median abs log2FC | within 2-fold |
|---|---|---|---|---|---|---|---|
| Bambu | matched | 37,587 | **0.807** | **0.838** | **0.289** | **0.488** | **0.662** |
| ours | matched | 36,741 | 0.791 | 0.818 | 0.298 | 0.556 | 0.651 |
| StringTie3 | matched | 35,670 | 0.789 | 0.825 | 0.366 | 0.957 | 0.526 |
| IsoQuant | matched | 22,775 | 0.787 | 0.837 | 0.419 | 1.278 | 0.254 |
| LRAA | matched | 31,091 | 0.781 | 0.789 | 0.319 | 0.692 | 0.619 |
| StringTie3 | expressed | 45,303 | **0.465** | **0.597** | 0.501 | — | — |
| ours | expressed | 45,303 | 0.427 | 0.546 | **0.431** | — | — |
| LRAA | expressed | 45,303 | 0.397 | 0.509 | 0.533 | — | — |
| Bambu | expressed | 45,303 | 0.395 | 0.556 | 0.410 | — | — |
| IsoQuant | expressed | 45,303 | 0.139 | 0.393 | 0.708 | — | — |

On ONT no method quantifies well, and ours is within noise of Bambu on the matched view (Spearman
0.791 vs 0.807, MARD 0.298 vs 0.289) and mid-field on the joint view. The reason is the same one
that limits ONT identification: 83% of ONT truth transcripts have no full-length read, so abundance
must be inferred from truncated reads through the positional model, and that model is misspecified
on this data — the profile intervals cover the truth only 51% of the time at their nominal level
(PacBio 60%), and a chain-free positional background explains ONT reads about as well as the fitted
kernel does (free-ε 0.86 under the span measure). Fixing the truncation kernel is therefore expected
to move ONT identification and quantification together; see `annotation_recovery_layer.md` §5 and the
open items below.

## Uncertainty

Every reported transcript carries a profile-likelihood interval for θ at the same BIC unit used for
identification. Coverage of the truth abundance is 0.60 on PacBio and 0.51 on ONT, i.e.
anti-conservative by roughly a factor two in width on both. The intervals are likelihood-based under
a misspecified positional model; a sandwich or resampling correction is future work. No other tool in
the comparison reports uncertainty at all.

## Open items

1. **Nonparametric truncation kernel** estimated from single-isoform loci, replacing the exponential.
   The evidence that this is the binding constraint on ONT is direct: interval coverage 0.51 and a
   free background weight of 0.86 under a chain-free positional measure.
2. **Junction-error component** in the likelihood: 18% of ONT reads carry a junction their source
   transcript does not have. They are currently absorbed by the background, and they are also the
   source of the false unique-read support behind most remaining false known calls.
3. **Interval calibration** once (1) lands, then a coverage table by abundance decile.
