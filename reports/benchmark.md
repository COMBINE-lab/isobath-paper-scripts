# Runtime and memory

*2026-09-09*

Every method on the same coordinate-sorted BAM, the same annotation, and 16 threads. Alignment is
excluded because it is shared: all of these consume an existing BAM. Our figure sums both stages,
graph construction and solving, since a user must run both; peak memory is the maximum across the
stages rather than the sum, because they run one after the other.

| platform | method | wall | peak memory |
|---|---|---|---|
| PacBio | stringtie3 | 97 s | 0.6 GB |
| | **ours** | **164 s** | **5.1 GB** |
| | bambu | 672 s | 11.5 GB |
| | isoquant | 905 s | 2.2 GB |
| Nanopore | stringtie3 | 99 s | 0.6 GB |
| | **ours** | **176 s** | **5.5 GB** |
| | bambu | 589 s | 7.8 GB |
| | isoquant | 954 s | 3.0 GB |

We are second fastest, 1.7 times StringTie3 and 3.3 to 5.5 times faster than Bambu and IsoQuant.
Memory sits mid-pack, above StringTie3 and IsoQuant and well under Bambu.

Since these numbers were taken, graph construction and the solver were both optimized: see the
sections below and `docs/decision_log.md`. Current PacBio figures are 22 s for construction (peak
0.28 GB) and 83 s for solving, about 105 s end to end against StringTie3's 97 s.

## Where the time goes

Solving is genuinely parallel: 1,470 s of CPU in 139 s of wall clock on PacBio, about 66% efficiency
on 16 threads. Graph construction was not, and a breakdown showed why. Of its original 40 s on
PacBio, 35 s was reading the BAM on a single thread.

Decompressing bgzf blocks is embarrassingly parallel, so BAM reading now uses a multithreaded
decoder while record parsing stays on the calling thread. Graph construction drops from 40 s to 25 s
on PacBio and from 67 s to 26 s on Nanopore, with byte-identical output in both cases. The remaining
20 s is record parsing at about 2.7 µs per record, which would need parsing itself to be
parallelized.

Peak memory is unchanged, because it is set by holding every read in memory rather than by
decompression. Reducing it means streaming reads into loci instead of collecting them first, which is
a larger change and was not made.
