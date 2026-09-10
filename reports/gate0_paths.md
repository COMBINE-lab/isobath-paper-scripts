# Gate 0: path-space audit on real loci (interim)

Source: `python/gate0_paths.py` on `build-loci` statistics for the LRGASP human simulations
(annotated GENCODE v38 basic + read-supported junctions ≥ 2 reads and ≥ 0.2% of spliced reads;
admissible ends as in `docs/decision_log.md`). Path counts are exact DP counts of source-to-sink
paths; the explicit oracle enumerates up to 20,000 paths per locus.

## PacBio (10M reads; 18,012 loci with reads)

| stratum (loci with ≥ 20 reads) | median paths | p90 | p99 | max | n |
|---|---|---|---|---|---|
| all | 36 | 1,618 | 4.6e5 | 1.6e20 | 13,287 |
| 1 annotated isoform | 2 | 16 | 373 | 1.0e6 | 2,618 |
| 2–4 annotated | 24 | 288 | 1.4e4 | 7.0e13 | 6,576 |
| 5–9 annotated | 224 | 4,042 | 8.6e5 | 3.4e10 | 3,176 |
| ≥ 10 annotated | 2,976 | 3.0e5 | 2.4e7 | 1.6e20 | 917 |

Loci above the 20k-path cap: 2.5% (3.4% of loci with ≥ 20 reads). Oracle sparsity (λ8 guided,
loci with ≥ 10 paths and ≥ 20 reads, n = 8,818): median 5 selected paths per locus (p90 14, max
45); |P|/|selected| median 16, p90 192, p99 1,295; 16% of loci ≥ 100, 1.5% ≥ 1,000.

## ONT (30M reads; 22,077 loci with reads)

| stratum (loci with ≥ 20 reads) | median paths | p90 | p99 | max | n |
|---|---|---|---|---|---|
| all | 2,009 | 1.1e8 | 9.6e12 | 1.0e27 | 15,473 |
| 1 annotated isoform | 24 | 2.1e5 | 1.2e10 | 5.2e13 | 3,722 |
| 2–4 annotated | 2,185 | 5.3e7 | 4.2e12 | 5.8e25 | 7,388 |
| 5–9 annotated | 37,744 | 1.2e9 | 7.3e13 | 1.0e27 | 3,384 |
| ≥ 10 annotated | 6.1e5 | 3.0e10 | 3.8e14 | 1.6e20 | 979 |

Loci above the 20k-path cap: 26% (37% of loci with ≥ 20 reads). Oracle sparsity (λ4 guided, n =
7,778 enumerable loci): median 3 selected paths per locus (p90 7, max 54); |P|/|selected| median
120, p90 1,764, p99 7,145; 54% of loci ≥ 100, 17% ≥ 1,000.

## Reading

The plan's computational-headroom criterion (|P(G)| / |selected| ≥ 100 for many difficult loci)
holds on ONT-like data for most enumerable loci and, by construction, for the 26–37% of loci that
cannot be enumerated at all. On PacBio it holds for a minority (16%). The path explosion on ONT is
driven by read-supported novel junctions (alignment noise at 30M reads) plus alternative ends; the
statistical question of what the joint model does with those loci is unresolved (the explicit oracle
skips them), which is precisely the case for an implicit solver, provided Gate -1B passes.
