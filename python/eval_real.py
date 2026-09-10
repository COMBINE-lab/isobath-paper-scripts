"""Evaluation on real data, where no truth exists.

The simulation supplies truth but also supplies the read-generating process, so a method tuned to that
process looks better than it is. On real libraries there is no truth, and the question has to be asked
differently: does a reported transcript agree with evidence that was not used to call it?

Three such lines of evidence are used here, none of which any method sees while calling.

1. Independent replication across platforms. The PacBio and Nanopore libraries are the same biological
   sample prepared and sequenced separately. A transcript structure called from one and independently
   called from the other is corroborated; one called from only a single platform is not. This is
   applied per method, so it measures each method's own reproducibility rather than agreement between
   methods.
2. Transcription start sites. CAGE peaks from six WTC11 libraries mark where transcription actually
   begins. A reported 5' end should land in one.
3. Cleavage and polyadenylation sites. The PolyASite atlas marks where 3' ends actually occur.

For each method the same rate is computed separately for its calls that match the annotation and for
those that do not. The annotated calls act as that method's own internal reference: they are the
structures we have the most external reason to believe, so the gap between a method's novel-call
support rate and its annotated-call support rate estimates how much less trustworthy its novel calls
are, without requiring a truth set and without comparing rates across methods that report different
numbers of transcripts.

Usage: uv run python eval_real.py --run-dir ../data/wtc11/run --annotation ../data/wtc11/annotation.gtf \
         --cage ../data/wtc11/orthogonal/cage_peaks.bed --polya ../data/wtc11/orthogonal/polya_sites.bed \
         --out ../reports/wtc11_real.tsv
"""

import argparse
import bisect
import collections
import os

import pandas as pd


def read_gtf(path):
    """Exons per transcript, in genomic order, with strand and chromosome."""
    exons = collections.defaultdict(list)
    meta = {}
    op = __import__("gzip").open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            a = line.rstrip("\n").split("\t")
            if len(a) < 9 or a[2] != "exon" or 'transcript_id "' not in a[8]:
                continue
            t = a[8].split('transcript_id "')[1].split('"')[0]
            exons[t].append((int(a[3]) - 1, int(a[4])))
            meta[t] = (a[0], a[6])
    return {t: (meta[t][0], meta[t][1], sorted(e)) for t, e in exons.items()}


def intron_chain(chrom, strand, ex):
    return (chrom, strand) + tuple(x for a, b in zip(ex, ex[1:]) for x in (a[1], b[0]))


def ends(strand, ex):
    """(5' end, 3' end) in genomic coordinates."""
    lo, hi = ex[0][0], ex[-1][1]
    return (lo, hi) if strand == "+" else (hi, lo)


class Sites:
    """Stranded intervals, queried by point with a tolerance."""

    def __init__(self, path):
        self.by = collections.defaultdict(list)
        with open(path) as f:
            for line in f:
                a = line.rstrip("\n").split("\t")
                if len(a) < 6:
                    continue
                self.by[(a[0], a[5])].append((int(a[1]), int(a[2])))
        self.starts = {}
        for k, v in self.by.items():
            v.sort()
            self.starts[k] = [s for s, _ in v]

    def hit(self, chrom, strand, pos, tol):
        v = self.by.get((chrom, strand))
        if not v:
            return False
        st = self.starts[(chrom, strand)]
        i = bisect.bisect_right(st, pos + tol)
        for j in range(max(0, i - 40), i):
            s, e = v[j]
            if s - tol <= pos <= e + tol:
                return True
        return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--cage", required=True)
    ap.add_argument("--polya", required=True)
    ap.add_argument("--tol", type=int, default=50)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pd.set_option("display.width", 260)

    print("reading annotation", flush=True)
    ann = read_gtf(a.annotation)
    ann_chains = {intron_chain(*v) for v in ann.values() if len(v[2]) > 1}
    cage, polya = Sites(a.cage), Sites(a.polya)
    print(f"{len(ann_chains)} annotated intron chains, {sum(len(v) for v in cage.by.values())} CAGE intervals, "
          f"{sum(len(v) for v in polya.by.values())} poly(A) clusters", flush=True)

    methods = {
        "ours": "oracle/solve.lambda256.g0-rep.gtf",
        "ours-id": "oracle/solve.lambda256.g0-id.gtf",
        "bambu": "baselines/bambu/bambu.expressed.gtf",
        "stringtie3": "baselines/stringtie3.gtf",
        "isoquant": "baselines/isoquant/OUT/OUT.transcript_models.gtf",
    }
    calls = {}
    for ds in ["pacbio", "ont"]:
        for m, rel in methods.items():
            p = os.path.join(a.run_dir, ds, rel)
            if not os.path.exists(p):
                continue
            g = read_gtf(p)
            recs = []
            for t, (chrom, strand, ex) in g.items():
                if len(ex) < 2:
                    continue
                ch = intron_chain(chrom, strand, ex)
                e5, e3 = ends(strand, ex)
                recs.append(dict(chain=ch, novel=ch not in ann_chains,
                                 cage=cage.hit(chrom, strand, e5, a.tol),
                                 polya=polya.hit(chrom, strand, e3, a.tol)))
            calls[(ds, m)] = pd.DataFrame(recs)
            print(f"{ds} {m}: {len(recs)} multi-exon calls", flush=True)

    rows = []
    for (ds, m), d in calls.items():
        other = calls.get(("ont" if ds == "pacbio" else "pacbio", m))
        repro = set(other.chain) if other is not None else None
        for label, sub in [("annotated", d[~d.novel]), ("novel", d[d.novel])]:
            if not len(sub):
                continue
            rows.append(dict(
                dataset=ds, method=m, calls=label, n=len(sub),
                cage_5p=sub.cage.mean(), polya_3p=sub.polya.mean(),
                both_ends=(sub.cage & sub.polya).mean(),
                other_platform=(sub.chain.isin(repro).mean() if repro is not None else float("nan")),
            ))
    out = pd.DataFrame(rows).sort_values(["dataset", "calls", "method"])
    print("\nfraction of calls corroborated by evidence not used to make them:")
    print(out.round(4).to_string(index=False))
    out.to_csv(a.out, sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
