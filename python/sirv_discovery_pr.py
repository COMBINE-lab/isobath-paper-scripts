"""Precision-recall for novel discovery on SIRV, sweeping each method's own knob.

The SIRV insufficient regime withholds 40% of the isoforms; a method must discover them. Reporting a
single operating point per method is misleading, because each method's default sits at a different
place on its own trade-off curve, and Bambu's default is not calibrated for a seven-gene reference (see
sirv_ndr_curve.py). This script sweeps the knob each method exposes -- Bambu's novel discovery rate,
our novel-abundance floor -- and reports precision and recall over the withheld isoforms for each
setting, so the curves can be compared rather than two arbitrary points.

Usage: uv run python sirv_discovery_pr.py [--out ../reports/sirv_discovery_pr.tsv]
"""

import argparse
import collections
import glob
import os
import re

import pandas as pd

ROOT = "/scratch1/txp-discovery-recomb2027/"


def read_gtf(path):
    exons = collections.defaultdict(list)
    attrs = {}
    with open(path) as f:
        for line in f:
            a = line.rstrip("\n").split("\t")
            if len(a) < 9 or 'transcript_id "' not in a[8]:
                continue
            t = a[8].split('transcript_id "')[1].split('"')[0]
            if a[2] == "exon":
                exons[t].append((int(a[3]), int(a[4])))
            elif a[2] == "transcript":
                attrs[t] = a[8]
    return exons, attrs


def intron_chain(ex):
    ex = sorted(ex)
    return tuple(x for a, b in zip(ex, ex[1:]) for x in (a[1], b[0]))


def attr(s, k):
    return s.split(k + ' "')[1].split('"')[0] if s and k + ' "' in s else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="../reports/sirv_discovery_pr.tsv")
    a = ap.parse_args()
    pd.set_option("display.width", 250)

    truth, _ = read_gtf(ROOT + "data/sirv/SIRV_Set4_Norm_Sequences_20210507/SIRV_isoforms_multi-fasta-annotation_C_20210507.gtf")
    held = {l.strip() for l in open(ROOT + "data/sirv/ann/withheld_ids.txt") if l.strip()}
    withheld = {intron_chain(truth[t]) for t in held if len(truth[t]) > 1}

    rows = []
    for ds in ["pacbio", "ont"]:
        # Bambu, swept over its novel discovery rate.
        for d in sorted(glob.glob(f"{ROOT}data/sirv/run/{ds}/insufficient/baselines/bambu*")):
            gtf = os.path.join(d, "bambu.expressed.gtf")
            if not os.path.exists(gtf):
                continue
            m = re.search(r"bambu_ndr([\d.]+)$", d)
            ex, _ = read_gtf(gtf)
            novel = [t for t in ex if t.startswith("Bambu") and len(ex[t]) > 1]
            chains = {intron_chain(ex[t]) for t in novel}
            complete_false = None
            cd = d.replace("/insufficient/", "/complete/")
            if os.path.exists(cd + "/bambu.expressed.gtf"):
                cex, _ = read_gtf(cd + "/bambu.expressed.gtf")
                complete_false = sum(1 for t in cex if t.startswith("Bambu"))
            rows.append(dict(dataset=ds, method="bambu", setting=("NDR " + m.group(1)) if m else "NDR default",
                             n_novel=len(novel), recovered=len(chains & withheld),
                             complete_regime_false=complete_false))
        # Ours, swept over the novel-abundance floor.
        px, pa = read_gtf(f"{ROOT}data/sirv/run/{ds}/insufficient/oracle/solve.lambda256.g0-rep.gtf")
        cx, ca = read_gtf(f"{ROOT}data/sirv/run/{ds}/complete/oracle/solve.lambda256.g0-rep.gtf")
        for th in [0.0, 0.01, 0.02, 0.05, 0.10]:
            novel = [t for t in px if attr(pa[t], "annotated_id") == "." and float(attr(pa[t], "theta")) >= th and len(px[t]) > 1]
            chains = {intron_chain(px[t]) for t in novel}
            cf = sum(1 for t in cx if attr(ca[t], "annotated_id") == "." and float(attr(ca[t], "theta")) >= th)
            rows.append(dict(dataset=ds, method="ours", setting=f"novel-min-theta {th}",
                             n_novel=len(novel), recovered=len(chains & withheld), complete_regime_false=cf))

    out = pd.DataFrame(rows)
    out["precision"] = out.recovered / out.n_novel.clip(lower=1)
    out["recall"] = out.recovered / len(withheld)
    out["f1"] = 2 * out.precision * out.recall / (out.precision + out.recall).replace(0, pd.NA)
    print(f"{len(withheld)} withheld multi-exon isoforms to discover\n")
    print(out.round(3).to_string(index=False))
    out.to_csv(a.out, sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
