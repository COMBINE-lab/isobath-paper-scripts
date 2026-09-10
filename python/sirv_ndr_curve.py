"""Bambu's novel-discovery rate on SIRV, swept explicitly.

Bambu chooses its NDR threshold by fitting a regression that needs at least fifty read classes both
matching and not matching the reference. SIRV has seven genes, so the fit is out of domain: Bambu
falls back to approximating the rate as one minus its model score and recommends a threshold that
admits nothing. Left at its default it therefore reports no novel transcript in any regime, which
looks like perfect precision in the complete regime and a total failure to discover in the
insufficient one. Both are the same artifact. This script evaluates Bambu across explicit NDR values
so its precision-recall behaviour on SIRV can be compared with our own penalty sweep.

Usage: uv run python sirv_ndr_curve.py [--out ../reports/sirv_ndr.tsv]
"""

import argparse
import collections
import glob
import os
import re

import pandas as pd

ROOT = "/scratch1/txp-discovery-recomb2027/"


def read_gtf(path):
    """Exons and transcript attributes keyed by transcript id."""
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="../reports/sirv_ndr.tsv")
    a = ap.parse_args()
    pd.set_option("display.width", 250)

    truth, _ = read_gtf(ROOT + "data/sirv/SIRV_Set4_Norm_Sequences_20210507/SIRV_isoforms_multi-fasta-annotation_C_20210507.gtf")
    held = {l.strip() for l in open(ROOT + "data/sirv/ann/withheld_ids.txt") if l.strip()}
    withheld = {intron_chain(truth[t]) for t in held if len(truth[t]) > 1}
    annotated = {intron_chain(e) for t, e in truth.items() if t not in held and len(e) > 1}

    rows = []
    for ds in ["pacbio", "ont"]:
        for regime in ["complete", "insufficient", "overannotated"]:
            base = f"{ROOT}data/sirv/run/{ds}/{regime}/baselines/"
            for d in sorted(glob.glob(base + "bambu*")):
                gtf = os.path.join(d, "bambu.expressed.gtf")
                if not os.path.exists(gtf):
                    continue
                m = re.search(r"bambu_ndr([\d.]+)$", d)
                ndr = float(m.group(1)) if m else float("nan")  # nan = Bambu's own choice
                ex, at = read_gtf(gtf)
                novel = [t for t in ex if t.startswith("Bambu")]
                chains = {intron_chain(ex[t]) for t in novel if len(ex[t]) > 1}
                rows.append(dict(
                    dataset=ds, regime=regime, ndr=ndr, n_reported=len(ex), n_novel=len(novel),
                    withheld_recovered=len(chains & withheld) if regime == "insufficient" else None,
                    withheld_total=len(withheld) if regime == "insufficient" else None,
                    novel_matching_annotated=len(chains & annotated),
                ))
    out = pd.DataFrame(rows).sort_values(["dataset", "regime", "ndr"], na_position="first")
    print(out.to_string(index=False))
    out.to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
