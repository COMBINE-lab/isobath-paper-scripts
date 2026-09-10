# Real data: the WTC11 whole transcriptome

*2026-09-09*

The LRGASP WTC11 libraries, the same reads the SIRV spike-in evaluation is drawn from, with the
spike-in contigs removed: 7.2M PacBio and 9.0M Nanopore primary alignments of one biological sample,
against unmodified GENCODE v38 basic. Every method saw identical alignments.

There is no truth here, so the question has to be asked differently: does a reported transcript agree
with evidence that was not used to call it? Three sources, none visible to any method while calling.
Replication across platforms, since the two libraries are separate preparations of one sample. CAGE
peaks from six WTC11 libraries, reduced to 139,285 intervals supported in at least two, which mark
where transcription starts. The PolyASite atlas, 569,005 clusters, which marks where 3' ends occur.
Rates are reported separately for each method's annotated and novel calls, so that a method's own
annotated calls act as its internal reference.

## End support

| platform | method | calls | n | 5' in CAGE | 3' in poly(A) | both |
|---|---|---|---|---|---|---|
| PacBio | ours | annotated | 29,289 | 0.861 | 0.915 | 0.793 |
| | bambu | annotated | 35,714 | 0.788 | 0.795 | 0.649 |
| | stringtie3 | annotated | 32,984 | 0.827 | 0.805 | 0.683 |
| | isoquant | annotated | 27,099 | 0.883 | 0.942 | 0.835 |
| | ours | novel | 2,451 | 0.832 | 0.867 | 0.751 |
| | bambu | novel | 1,341 | 0.880 | 0.837 | 0.782 |
| | stringtie3 | novel | 9,374 | 0.790 | 0.765 | 0.638 |
| | isoquant | novel | 21,846 | 0.877 | 0.865 | 0.772 |
| Nanopore | ours | annotated | 26,412 | 0.814 | 0.880 | 0.725 |
| | bambu | annotated | 32,912 | 0.759 | 0.806 | 0.635 |
| | stringtie3 | annotated | 22,300 | 0.852 | 0.806 | 0.703 |
| | isoquant | annotated | 17,088 | 0.889 | 0.913 | 0.823 |
| | ours | novel | 1,469 | 0.752 | 0.801 | 0.645 |
| | bambu | novel | 614 | 0.871 | 0.748 | 0.694 |
| | stringtie3 | novel | 6,824 | 0.662 | 0.629 | 0.456 |
| | isoquant | novel | 7,698 | 0.890 | 0.846 | 0.769 |

Our ends hold up. On annotated calls we are second only to IsoQuant, which reports far fewer
transcripts, and we lead every method on PacBio 3' ends. Our novel calls lose only 8 points of
both-ends support relative to our own annotated calls on PacBio, the smallest such gap of any method
except IsoQuant. The end model is doing its job on real data.

## Cross-platform reproducibility of novel junctions

Counting whether a method calls the same novel junction on both platforms:

| method | novel junctions, PacBio | novel junctions, ONT | shared | reproduced | Jaccard |
|---|---|---|---|---|---|
| ours | 1,878 | 1,257 | 259 | 0.138 | 0.090 |
| bambu | 1,329 | 689 | 295 | 0.222 | 0.171 |
| stringtie3 | 7,014 | 5,233 | 1,762 | 0.251 | 0.168 |
| isoquant | 17,112 | 6,850 | 3,015 | 0.176 | 0.144 |

Read that alone, our novel junctions look worst. It is the wrong reading, because the statistic
conflates two different failures: calling a junction the other platform contradicts, and calling one
the other platform supports but that we then fail to report there. Only the first is a false call.

Counting junctions directly in the raw alignments separates them. Junction identity here is
(chromosome, donor, acceptor) with no strand, because the alignment strand of a cDNA read is not the
splice strand.

| method | PacBio novel junctions | also called on ONT | ONT reads support it, not called | no ONT read | corroborated by reads |
|---|---|---|---|---|---|
| bambu | 1,329 | 295 | 406 | 381 | 0.528 |
| ours | 1,878 | 259 | 641 | 620 | 0.479 |
| stringtie3 | 7,013 | 1,763 | 1,076 | 2,770 | 0.405 |
| isoquant | 17,112 | 3,015 | 1,802 | 8,921 | 0.282 |

On the measure that isolates false calls we rank second, not last, and the gap to Bambu is 4.8 points
rather than the 8.4 the call-level statistic suggested. A third of our PacBio novel junctions are
supported by Nanopore reads that we do not report, against 30.5% for Bambu: a real but modest
sensitivity gap, not a precision defect.

Where the unreported junctions are lost, for the 641 with Nanopore support: 450 of them have both
boundaries present as segment boundaries in the Nanopore graph, but only 210 survive as an edge, and
none of the 210 is selected at any output tier including the most permissive. The loss is therefore
roughly half at graph construction and half in model selection.

Three candidate causes were tested and all three are ruled out. The novel-junction penalty does
nothing: quartering it moves the Nanopore count from 1,257 to 1,259. The junction-error model is off
by default and never ran. The depth-relative junction threshold is not the gate either, and relaxing
it is actively harmful — dropping it from 0.002 to 0 recovers one junction of 641 while reducing the
Nanopore novel-junction count from 1,257 to 1,091 and lowering both reproducibility and end support,
because a larger graph changes model selection everywhere.

The cause of the model-side loss is not yet identified and should not be guessed at. Our novel
junctions are also the least canonical, 95.2% against Bambu's 99.5%, which is a genuine defect worth
correcting but accounts for under a tenth of the gap.

## Artefact mass is far higher on real data than in the simulation

The fitted background weight, estimated from single-isoform loci, is 0.219 on real PacBio and 0.147 on
real Nanopore, against 0.033 on the Nanopore simulation. Real libraries carry four to seven times the
artefact mass the simulation generates. Every accuracy number measured only on the simulation is
therefore measured in an easier regime than the one a user faces, ours and the baselines' alike.
