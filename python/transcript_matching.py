"""Transcript matching with explicit multiplicity and deterministic endpoint tie-breaking.

Each prediction and truth transcript can participate in at most one match. Matching maximizes
cardinality, then minimizes total absolute error at the two genomic ends. An intron-chain match
ignores ends for eligibility; a full match additionally requires both ends within the tolerance.
Single-exon chain matching, when requested, requires >=80% reciprocal exon overlap.
"""

from collections import defaultdict
from dataclasses import dataclass
import gzip
import re

import numpy as np
from scipy.optimize import linear_sum_assignment


@dataclass(frozen=True)
class Transcript:
    chrom: str
    strand: str
    exons: tuple

    @property
    def start(self):
        return self.exons[0][0]

    @property
    def end(self):
        return self.exons[-1][1]

    @property
    def ends(self):
        return (self.end, self.start) if self.strand == "-" else (self.start, self.end)


def chain_key(tx, include_mono=False):
    """Exact chrom/strand/chain key; optional mono keys include exact exon coordinates."""
    if len(tx.exons) < 2:
        return (tx.chrom, tx.strand, ("mono", tx.start, tx.end)) if include_mono else None
    return (tx.chrom, tx.strand, tuple((a[1], b[0]) for a, b in zip(tx.exons, tx.exons[1:])))


def load_transcripts(path):
    exons, meta = defaultdict(list), {}
    path = str(path)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line_no, line in enumerate(handle, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{path}:{line_no}: expected nine GTF columns")
            if fields[2] != "exon":
                continue
            match = re.search(r'(?:^|;)\s*transcript_id\s+"([^"]+)"', fields[8])
            if match is None:
                raise ValueError(f"{path}:{line_no}: exon lacks transcript_id")
            tid = match.group(1)
            location = (fields[0], fields[6])
            if tid in meta and meta[tid] != location:
                raise ValueError(f"{path}:{line_no}: transcript {tid} has conflicting chromosome/strand")
            start, end = int(fields[3]) - 1, int(fields[4])
            if start < 0 or end <= start or fields[6] not in ("+", "-", "."):
                raise ValueError(f"{path}:{line_no}: invalid exon coordinates or strand")
            meta[tid] = location
            exons[tid].append((start, end))
    result = {}
    for tid, values in exons.items():
        values.sort()
        if any(a[1] >= b[0] for a, b in zip(values, values[1:])):
            raise ValueError(f"{path}: overlapping, duplicate, or touching exons for {tid}")
        result[tid] = Transcript(*meta[tid], tuple(values))
    return result


def _groups(pred, truth):
    groups = defaultdict(lambda: ({}, {}))
    mono = defaultdict(list)
    for side, txs in enumerate((pred, truth)):
        for tid, tx in txs.items():
            key = chain_key(tx)
            if key is not None:
                groups[key][side][tid] = tx
            else:
                mono[(tx.chrom, tx.strand)].append((tx.start, tx.end, side, tid, tx))
    yield from groups.values()
    # Split single-exon records into disjoint overlap components before allocating match matrices.
    for records in mono.values():
        component, end = ({}, {}), -1
        for start, stop, side, tid, tx in sorted(records, key=lambda r: r[:4]):
            if start >= end and (component[0] or component[1]):
                yield component
                component = ({}, {})
            component[side][tid] = tx
            end = max(end, stop)
        yield component


def match_transcripts(pred, truth, end_tol=None):
    if end_tol is not None and end_tol < 0:
        raise ValueError("end tolerance must be nonnegative")
    matches = {}
    for queries, refs in _groups(pred, truth):
        qids, tids = sorted(queries), sorted(refs)
        if not qids or not tids:
            continue
        qs = np.array([(queries[q].start, queries[q].end) for q in qids], dtype=np.int64)
        ts = np.array([(refs[t].start, refs[t].end) for t in tids], dtype=np.int64)
        distance = np.abs(qs[:, None, :] - ts[None, :, :])
        eligible = np.ones(distance.shape[:2], dtype=bool)
        if len(queries[qids[0]].exons) == 1:
            overlap = np.maximum(0, np.minimum(qs[:, None, 1], ts[None, :, 1]) - np.maximum(qs[:, None, 0], ts[None, :, 0]))
            eligible &= overlap >= 0.8 * np.maximum((qs[:, 1] - qs[:, 0])[:, None], (ts[:, 1] - ts[:, 0])[None, :])
        if end_tol is not None:
            eligible &= (distance <= end_tol).all(axis=2)
        cost = distance.sum(axis=2).astype(float)
        # One ineligible edge must cost more than all possible eligible edges together.
        forbidden = (cost.max(initial=0) + 1) * (min(cost.shape) + 1)
        cost[~eligible] = forbidden
        qi, ti = linear_sum_assignment(cost)
        matches.update((qids[i], tids[j]) for i, j in zip(qi, ti) if eligible[i, j])
    return matches


def known_ids(txs, annotation, end_tol=None):
    """Annotation membership permits reuse of an annotation entry, unlike recovery matching."""
    ann_groups = defaultdict(list)
    mono_groups = defaultdict(list)
    for tx in annotation.values():
        ann_groups[chain_key(tx, include_mono=True)].append(tx)
        if len(tx.exons) == 1:
            mono_groups[(tx.chrom,tx.strand)].append(tx)
    known = set()
    for tid, tx in txs.items():
        candidates = ann_groups.get(chain_key(tx, include_mono=True), [])
        if len(tx.exons) == 1 and end_tol is not None:
            candidates = [t for t in mono_groups[(tx.chrom,tx.strand)]
                          if min(tx.end,t.end)-max(tx.start,t.start) >= 0.8*max(tx.end-tx.start,t.end-t.start)]
        if any(end_tol is None or (abs(tx.start - t.start) <= end_tol and abs(tx.end - t.end) <= end_tol) for t in candidates):
            known.add(tid)
    return known


def union_loci(collections):
    """Joint strand-specific span-overlap components for all evaluated methods and reference sets.

    Returns a (collection name, transcript ID) -> unit map plus explicit unit intervals. Components
    merge transitively, preventing a shared/read-connected locus from crossing a bin boundary.
    """
    records = defaultdict(list)
    for label, txs in collections.items():
        for tid, tx in txs.items():
            records[(tx.chrom, tx.strand)].append((tx.start, tx.end, label, tid))
    assignment, units = {}, []
    for (chrom, strand), values in sorted(records.items()):
        members, start, end = [], None, None
        def emit():
            if not members:
                return
            unit = f"{chrom}:{strand}:{start}-{end}"
            units.append(dict(unit=unit, chrom=chrom, strand=strand, start=start, end=end, resampling_unit="union_locus"))
            for label, tid in members:
                assignment[(label, tid)] = unit
        for s, e, label, tid in sorted(values):
            if end is None or s >= end:
                emit()
                members, start, end = [], s, e
            members.append((label, tid))
            end = max(end, e)
        emit()
    return assignment, units
