"""Report rate of a set of target transcripts (decoys or read-depleted annotated isoforms) per method.

A target counts as reported by a method if a prediction's intron chain equals the target's
(gffcompare class '='). Targets are restricted to those inside a panel region (same strand) and
predictions to those overlapping one, as in eval_gtf.py.

Usage: uv run python control_report.py --targets-gtf decoys.gtf [--target-ids ids.txt] \
         --pred name=a.gtf ... --regions panel_heldout.tsv [--kinds decoy_ids.tsv] --out report.tsv
"""

import argparse
import collections
import os
import subprocess
import tempfile

import pandas as pd

from eval_gtf import load_gtf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets-gtf", required=True)
    ap.add_argument("--target-ids", help="restrict targets to these ids (one per line)")
    ap.add_argument("--pred", nargs="+", required=True)
    ap.add_argument("--regions", required=True)
    ap.add_argument("--kinds", help="TSV with columns transcript,kind (per-kind breakdown)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    tg = load_gtf(a.targets_gtf)
    ids = set(tg)
    if a.target_ids:
        ids &= {l.strip() for l in open(a.target_ids) if l.strip()}
    rg = pd.read_csv(a.regions, sep="\t")
    regions = collections.defaultdict(list)
    for _, r in rg.iterrows():
        regions[(r.chrom, r.strand)].append((int(r.start), int(r.end)))

    def in_region(chrom, strand, s, e, contained):
        for (rs, re_) in regions.get((chrom, strand), []):
            if contained and rs <= s and e <= re_:
                return True
            if not contained and s < re_ and rs < e:
                return True
        return False

    targets = {t for t in ids if tg[t][4] > 1 and in_region(tg[t][0], tg[t][1], tg[t][2], tg[t][3], True)}
    kinds = pd.read_csv(a.kinds, sep="\t").set_index("transcript")["kind"] if a.kinds else None
    # Write the target-only GTF once for gffcompare.
    with tempfile.TemporaryDirectory() as wd:
        tpath = os.path.join(wd, "targets.gtf")
        op = open
        with (open(a.targets_gtf) if not a.targets_gtf.endswith(".gz") else __import__("gzip").open(a.targets_gtf, "rt")) as f, open(tpath, "w") as o:
            for line in f:
                if line.startswith("#"):
                    continue
                p = line.split("\t")
                if len(p) < 9 or p[2] != "exon":
                    continue
                tid = p[8].split('transcript_id "')[1].split('"')[0]
                if tid in targets:
                    o.write(line)
        rows = []
        for spec in a.pred:
            name, path = spec.split("=", 1)
            pred = load_gtf(path)
            pred_ids = {t for t, v in pred.items() if v[4] > 1 and in_region(v[0], v[1], v[2], v[3], False)}
            d = os.path.join(wd, name.replace("/", "_"))
            os.makedirs(d)
            os.symlink(os.path.abspath(path), os.path.join(d, "q.gtf"))
            subprocess.run(["gffcompare", "-r", tpath, "-o", "gc", "q.gtf"], check=True, capture_output=True, cwd=d)
            tmap = pd.read_csv(os.path.join(d, "gc.q.gtf.tmap"), sep="\t")
            hit = set(tmap[(tmap.class_code == "=") & tmap.qry_id.isin(pred_ids)].ref_id) & targets
            row = dict(method=name, n_targets=len(targets), n_reported=len(hit), rate=len(hit) / max(len(targets), 1), n_pred=len(pred_ids))
            if kinds is not None:
                for k in sorted(set(kinds.loc[[t for t in targets if t in kinds.index]])):
                    tk = {t for t in targets if t in kinds.index and kinds[t] == k}
                    row[f"n_{k}"] = len(tk)
                    row[f"rate_{k}"] = len(hit & tk) / max(len(tk), 1)
            rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(a.out, sep="\t", index=False, float_format="%.4f")
    print(df.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
