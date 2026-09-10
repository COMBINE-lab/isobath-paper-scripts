"""Gate -1B-lite analysis: evaluate baselines and the oracle on the solved-locus panel.

Steps
 1. Locus panel = built loci with reads >= --min-reads, 10 <= n_paths <= --path-cap, split into
    dev / held-out by a hash of the locus id (2:1).
 2. For each split, evaluate every prediction GTF (baselines, oracle at each λ/prior) restricted to
    the panel regions, with truth restricted to expressed multi-exon transcripts inside the regions.
 3. Strata (full-length support) and the mechanical failure audit for each method.
 4. Tables: summary.tsv (per method/metric/split), strata.tsv, audit.summary.tsv, pr.png.

Usage: uv run python gate1b_report.py --exp experiments/gate_minus1B/pacbio \
          --truth data/lrgasp/human_simulation/ground_truth/truth_expressed.gtf \
          --counts data/lrgasp/human_simulation/ground_truth/hs_GENCODE38.basic_annotation.counts.tsv.gz
"""

import argparse
import glob
import os
import subprocess
import zlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))


def run(cmd):
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exp", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--min-reads", type=int, default=20)
    ap.add_argument("--path-cap", type=int, default=20000)
    ap.add_argument("--annotation", default=os.path.join(HERE, "..", "experiments/gate_minus1B/pacbio/baselines/annotation.gtf"), help="annotation given to the methods (known/novel call split)")
    ap.add_argument("--truth-subset", help="file of truth transcript ids to evaluate against (e.g. expressed minus read-depleted)")
    ap.add_argument("--genomewide-oracle", default=r"lambda(8|128|256|512)\.g0(-id|-rep)?$", help="regex over oracle method names to include in the genome-wide (unrestricted) evaluation")
    ap.add_argument("--baselines", nargs="*", default=["stringtie3=baselines/stringtie3/stringtie3.gtf", "isoquant=baselines/isoquant/OUT/OUT.transcript_models.gtf", "bambu=baselines/bambu/bambu.expressed.gtf", "lraa=baselines/lraa/lraa.gtf", "flair=baselines/flair/flair.isoforms.gtf"])
    a = ap.parse_args()
    E = a.exp
    out = os.path.join(E, "eval")
    os.makedirs(out, exist_ok=True)

    stats = pd.read_csv(os.path.join(E, "oracle/loci.stats.tsv"), sep="\t")
    solved = pd.read_csv(os.path.join(E, "oracle/solve.loci.tsv"), sep="\t")
    panel = stats.merge(solved, on="locus", suffixes=("", "_s"))
    panel = panel[(~panel.skipped) & (panel.n_reads >= a.min_reads) & (panel.n_paths >= 10)]
    panel["split"] = panel.locus.map(lambda s: "heldout" if zlib.crc32(s.encode()) % 3 == 0 else "dev")
    print("panel loci:", len(panel), panel.split.value_counts().to_dict())
    print("panel path counts: median %.0f p90 %.0f max %.0f" % tuple(panel.n_paths.quantile([0.5, 0.9, 1.0])))
    for split in ["dev", "heldout", "all"]:
        sub = panel if split == "all" else panel[panel.split == split]
        sub[["locus", "chrom", "strand", "start", "end"]].to_csv(os.path.join(out, f"panel_{split}.tsv"), sep="\t", index=False)

    preds = []
    for b in a.baselines:
        name, rel = b.split("=", 1)
        p = os.path.join(E, rel)
        if os.path.exists(p):
            preds.append(f"{name}={p}")
        else:
            print("missing baseline", p)
    for g in sorted(glob.glob(os.path.join(E, "oracle/solve.lambda*.gtf"))):
        base = os.path.basename(g).replace("solve.", "").replace(".gtf", "")
        preds.append(f"oracle-{base}={g}")

    frames = []
    strata = []
    for split in ["dev", "heldout", "all"]:
        o = os.path.join(out, f"eval_{split}.tsv")
        extra = ["--truth-subset", a.truth_subset] if a.truth_subset else []
        run(["uv", "run", "python", os.path.join(HERE, "eval_gtf.py"), "--truth", a.truth, "--annotation", a.annotation, *extra, "--pred", *preds, "--support", os.path.join(E, "truth_support.tsv"), "--counts", a.counts, "--regions", os.path.join(out, f"panel_{split}.tsv"), "--out", o])
        df = pd.read_csv(o, sep="\t")
        df["split"] = split
        frames.append(df)
        st = pd.read_csv(o.replace(".tsv", ".strata.tsv"), sep="\t")
        st["split"] = split
        strata.append(st)
        run(["uv", "run", "python", os.path.join(HERE, "audit_failures.py"), "--support", os.path.join(E, "truth_support.tsv"), "--truthcheck", os.path.join(E, "oracle/truthcheck.tsv"), "--per-truth", o.replace(".tsv", ".per_truth.tsv"), "--out", os.path.join(out, f"audit_{split}.tsv")])
    # Genome-wide baseline numbers for context (no region restriction).
    o = os.path.join(out, "eval_genomewide.tsv")
    import re

    gw = [p for p in preds if not p.startswith("oracle") or re.search(a.genomewide_oracle, p.split("=", 1)[0])]
    extra = ["--truth-subset", a.truth_subset] if a.truth_subset else []
    run(["uv", "run", "python", os.path.join(HERE, "eval_gtf.py"), "--truth", a.truth, "--annotation", a.annotation, *extra, "--pred", *gw, "--support", os.path.join(E, "truth_support.tsv"), "--counts", a.counts, "--out", o])

    summary = pd.concat(frames)
    summary.to_csv(os.path.join(out, "summary.tsv"), sep="\t", index=False, float_format="%.4f")
    pd.concat(strata).to_csv(os.path.join(out, "strata.tsv"), sep="\t", index=False, float_format="%.4f")

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
    for ax, metric in zip(axes, ["intron_chain", "full"]):
        d = summary[(summary.split == "heldout") & (summary.metric == metric)]
        for prior in ["free", "guided"]:
            o_ = d[d.method.str.contains(f"oracle-lambda.*\\.{prior}$")].copy()
            o_["lam"] = o_.method.str.extract(r"lambda([0-9]+(?:\.[0-9]+)?)\.").astype(float)
            o_ = o_.sort_values("lam")
            ax.plot(o_.recall, o_.precision, marker="o", label=f"oracle L1 ({prior}), λ sweep")
        for m in d[~d.method.str.startswith("oracle")].method.unique():
            r = d[d.method == m].iloc[0]
            ax.scatter([r.recall], [r.precision], marker="s", s=60, label=m)
        ax.set_title(f"held-out panel, {metric} match")
        ax.set_xlabel("recall")
        ax.set_ylabel("precision")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "pr.png"), dpi=130)
    print(summary[summary.split == "heldout"].sort_values(["metric", "f1"], ascending=[True, False]).to_string(index=False))


if __name__ == "__main__":
    main()
