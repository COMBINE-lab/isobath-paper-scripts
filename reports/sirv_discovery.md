# Novel discovery on SIRV: sweeping each method's own knob

*2026-09-09*

## Why the earlier comparison was wrong

Our first SIRV comparison put our default operating point against Bambu's default operating point and
reported that in the complete regime we make 43 novel calls to Bambu's zero, F1 0.71 against 1.00. That
comparison does not hold up, for two reasons.

**Bambu's default is not calibrated on SIRV.** Bambu selects its novel discovery rate by fitting a
cubic regression of discovery rate on model score, and requires at least fifty read classes both
matching and not matching the reference before it will trust the fit
(`calculateNDROnTranscripts`, `env/src/bambu/R/bambu-extendAnnotations-utilityExtend.R:180`). SIRV has
seven genes. Every SIRV run logs

    WARNING - Less than 50 TRUE or FALSE read classes for NDR precision stabilization.
    NDR will be approximated as: (1 - Transcript Model Prediction Score)

after which Bambu recommends a rate of 0 in the complete and over-annotated regimes and 0.172 (PacBio)
or 0.213 (ONT) in the insufficient one, at which nothing passes. Its perfect precision in the complete
regime and its zero recovery in the insufficient regime are the same artifact. We were running Bambu
correctly and at its documented defaults; the defaults simply do not calibrate on a reference this
small.

**A single operating point per method is not a comparison.** Each method exposes a knob and each
default sits somewhere different on its own curve. The comparison has to sweep both.

## The sweep

Bambu was rerun at explicit discovery rates (`scripts/sirv_bambu_ndr.sh`); we were swept over the
novel-abundance floor described below. Truth is the 25 withheld multi-exon isoforms of the insufficient
regime, matched by intron chain. The last column counts novel calls in the *complete* regime, where
every novel call is false by construction, at the same setting.

### PacBio

| method | setting | novel calls | recovered | precision | recall | F1 | false calls, complete regime |
|---|---|---|---|---|---|---|---|
| bambu | default | 0 | 0 | – | 0.00 | – | 0 |
| bambu | rate 0.5 | 3 | 3 | 1.000 | 0.12 | 0.214 | 0 |
| bambu | rate 0.7 | 8 | 8 | 1.000 | 0.32 | 0.485 | 0 |
| bambu | rate 0.9 | 13 | 13 | 1.000 | 0.52 | 0.684 | 0 |
| bambu | rate 1.0 | 13 | 13 | 1.000 | 0.52 | 0.684 | 0 |
| ours | floor 0.01 | 28 | 21 | 0.750 | 0.84 | **0.792** | 13 |
| ours | floor 0.02 | 24 | 19 | 0.792 | 0.76 | 0.776 | 11 |
| ours | floor 0.05 | 18 | 15 | 0.833 | 0.60 | 0.698 | 6 |

### ONT

| method | setting | novel calls | recovered | precision | recall | F1 | false calls, complete regime |
|---|---|---|---|---|---|---|---|
| bambu | default | 0 | 0 | – | 0.00 | – | 0 |
| bambu | rate 0.5 | 5 | 4 | 0.800 | 0.16 | 0.267 | 0 |
| bambu | rate 0.9 | 12 | 7 | 0.583 | 0.28 | 0.378 | 2 |
| bambu | rate 1.0 | 12 | 7 | 0.583 | 0.28 | 0.378 | 4 |
| ours | floor 0.01 | 42 | 19 | 0.452 | 0.76 | 0.567 | 31 |
| ours | floor 0.02 | 32 | 17 | 0.531 | 0.68 | **0.596** | 18 |
| ours | floor 0.05 | 21 | 11 | 0.524 | 0.44 | 0.478 | 13 |
| ours | floor 0.10 | 12 | 7 | 0.583 | 0.28 | 0.378 | 8 |

## What the curves say

Bambu is the more precise method inside the range it can reach, and on PacBio it is perfectly precise
there: every novel call it makes at any rate is a withheld isoform. But it saturates. Raising its
discovery rate to 1.0, the most permissive setting it accepts, still recovers only 13 of 25 withheld
isoforms on PacBio and 7 of 25 on ONT, and going from 0.9 to 1.0 adds nothing. The limit is its
candidate construction, not its threshold, so no choice of the knob reaches the recall we operate at.

Our curve extends past Bambu's endpoint on both technologies and attains a higher best F1: 0.792 against
0.684 on PacBio, 0.596 against 0.378 on ONT.

The ONT row at floor 0.10 is the honest matched comparison: 12 novel calls, 7 recovered, precision
0.583, recall 0.28 — identical to Bambu at its most permissive setting. At matched volume our ONT
discovery equals Bambu's, and we can trade further up the recall curve where Bambu cannot follow. What
we do not match is the complete regime, where at that same setting we make 8 false calls to Bambu's 2.
Our ONT novel calls carry more false structure at every volume, and the floor reduces but does not
remove it.

## The novel-abundance floor

The false novel calls in the complete regime sit at low share of their locus: ONT median fitted
abundance 0.015, against 0.118 for annotated calls. Genuine discoveries do not. `--novel-min-theta`
applies a relative-abundance floor to unannotated candidates only, so it cannot affect in-catalog
accuracy.

At the default of 0.01 it is free on every measurement available. SIRV ONT complete-regime false calls
fall from 43 to 32 with withheld recovery unchanged at 19 of 25 and annotated reporting unchanged at 57;
PacBio is unchanged in both regimes; on the LRGASP ONT genome-wide predictions it retains 1,313 of 1,314
correct novel calls and lifts novel-call precision from 0.579 to 0.597.

Raising it further is not free, and the simulation understates the cost badly. A floor of 0.05 appeared
to cost 1.7% of discoveries on LRGASP but drops SIRV ONT withheld recovery from 19 of 25 to 11 of 25.
The floor is therefore exposed as a knob and left at the free setting by default, and the simulation
alone is not adequate for choosing its value.
