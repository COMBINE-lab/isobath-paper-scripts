#!/usr/bin/env python3
"""Evaluate Marlin conditional profile-likelihood intervals (--intervals true)
and ambiguity-family containment/coverage on the held-out 180-gene simulation.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ.get("TXP_ROOT", "/scratch1/txp-discovery-recomb2027"))
ISOBATH = Path(os.environ.get("ISOBATH_BIN", "isobath"))
GENOME = ROOT / "data/refs/GRCh38.primary_assembly.genome.fa"
SIM_DIR = ROOT / "experiments/revision_r2/independent_simulation"
OUT = ROOT / "cache/revision_r4/intervals_eval_v02"

DATASETS = [
    "r2_validation_high_quality_r1",
    "r2_validation_high_quality_r2",
    "r2_validation_noisy_r1",
    "r2_validation_noisy_r2",
]


def parse_gtf_chains(gtf_path: Path):
    """Return {tx_id: (chrom, strand, tuple_of_introns, (start, end), gene_id)}."""
    exons = defaultdict(list)
    meta = {}
    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            a = line.rstrip("\n").split("\t")
            if len(a) < 9 or a[2] != "exon":
                continue
            chrom, _, _, s, e, _, strand, _, attr = a
            m_tx = re.search(r'transcript_id "([^"]+)"', attr)
            m_gn = re.search(r'gene_id "([^"]+)"', attr)
            if not m_tx:
                continue
            tid = m_tx.group(1)
            gid = m_gn.group(1) if m_gn else ""
            exons[tid].append((int(s), int(e)))
            meta[tid] = (chrom, strand, gid)
    res = {}
    for tid, ex in exons.items():
        ex.sort()
        chrom, strand, gid = meta[tid]
        # 1-based inclusive exons -> intron tuple of (ex[i][1]+1, ex[i+1][0]-1) or exact splice pairs (ex[i][1], ex[i+1][0])
        # Check Marlin's identify.tsv exon coords (0-based half-open vs 1-based inclusive) dynamically below!
        res[tid] = (chrom, strand, tuple(ex), gid)
    return res


def parse_identify_exons(exon_str: str):
    """Parse Marlin identify.tsv exons string 's1-e1,s2-e2,...' -> tuple of (int(s), int(e))."""
    pairs = []
    for part in exon_str.split(","):
        s, e = part.split("-")
        pairs.append((int(s), int(e)))
    pairs.sort()
    return tuple(pairs)


def introns_from_exons(exons: tuple[tuple[int, int], ...], one_based_start: bool) -> tuple[tuple[int, int], ...]:
    """Canonical intron coordinates (0-based half-open intron [e_i, s_{i+1}))."""
    if len(exons) < 2:
        return ()
    if one_based_start:
        # GTF 1-based inclusive [s, e] -> 0-based half-open [s-1, e]
        return tuple((exons[i][1], exons[i + 1][0] - 1) for i in range(len(exons) - 1))
    else:
        # 0-based half-open [s, e) -> intron is [e_i, s_{i+1})
        return tuple((exons[i][1], exons[i + 1][0]) for i in range(len(exons) - 1))


def run_marlin_intervals(ds: str) -> tuple[Path, float]:
    out_dir = OUT / ds
    out_dir.mkdir(parents=True, exist_ok=True)
    id_tsv = out_dir / "assembly.identify.tsv"
    meta = out_dir / "timing.json"
    if id_tsv.exists() and meta.exists():
        return out_dir, json.loads(meta.read_text())["wall_seconds"]
    ds_dir = SIM_DIR / ds
    preset = "pacbio" if "high_quality" in ds else "ont"
    cmd = [
        str(ISOBATH),
        "assemble",
        "--bam", str(ds_dir / "reads.bam"),
        "--gtf", str(ds_dir / "annotation.gtf"),
        "--genome", str(GENOME),
        "--preset", preset,
        "--out-dir", str(out_dir),
        "--threads", "16",
        "--intervals", "true",
        "--force",
    ]
    t0 = time.perf_counter()
    with open(out_dir / "marlin.log", "w") as lf:
        p = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
    dt = round(time.perf_counter() - t0, 2)
    if p.returncode != 0:
        raise RuntimeError(f"Marlin failed on {ds}:\n" + (out_dir / "marlin.log").read_text()[-1500:])
    meta.write_text(json.dumps({"wall_seconds": dt}) + "\n")
    print(f"  [marlin --intervals true] {ds}: {dt:.2f}s", flush=True)
    return out_dir, dt


def evaluate_dataset(ds: str, out_dir: Path, dt: float) -> dict:
    ds_dir = SIM_DIR / ds
    truth_gtf = parse_gtf_chains(ds_dir / "truth.gtf")
    tc = pd.read_csv(ds_dir / "truth_counts.tsv", sep="\t")
    # Build truth map by (chrom, strand, introns)
    # Note: first check whether Marlin identify.tsv uses 0-based half-open or 1-based inclusive exons!
    idf = pd.read_csv(out_dir / "assembly.identify.tsv", sep="\t")
    fdf = pd.read_csv(out_dir / "assembly.families.tsv", sep="\t")

    # Detect coordinate convention of identify.tsv by matching annotated_id to truth.gtf
    sample_matches_0based = 0
    sample_matches_1based = 0
    for _, row in idf.head(100).iterrows():
        aid = str(row["annotated_id"])
        if aid in truth_gtf:
            t_ex = truth_gtf[aid][2]
            m_ex = parse_identify_exons(str(row["exons"]))
            if len(t_ex) >= 2 and len(m_ex) >= 2:
                if introns_from_exons(t_ex, True) == introns_from_exons(m_ex, False):
                    sample_matches_0based += 1
                if introns_from_exons(t_ex, True) == introns_from_exons(m_ex, True):
                    sample_matches_1based += 1
    marlin_one_based = sample_matches_1based > sample_matches_0based

    # Map truth transcripts -> (chrom, strand, introns)
    tc_reads = dict(zip(tc["transcript"], tc["reads"]))
    tc_weight = dict(zip(tc["transcript"], tc["weight"]))
    tc_gene = dict(zip(tc["transcript"], tc["gene"]))

    # Group truth transcripts by (chrom, strand, introns) AND by gene
    truth_by_chain = defaultdict(list)
    gene_total_reads = tc.groupby("gene")["reads"].sum().to_dict()
    gene_total_weight = tc.groupby("gene")["weight"].sum().to_dict()
    for tid, (chrom, strand, exons, gid) in truth_gtf.items():
        r = float(tc_reads.get(tid, 0.0))
        if r <= 0:
            continue
        ic = introns_from_exons(exons, True)
        truth_by_chain[(chrom, strand, ic)].append((tid, gid, r, float(tc_weight.get(tid, 0.0))))

    # Also compute locus-level true read sum by mapping each Marlin locus to overlapping truth genes
    # Using locus coords in locus name: L<idx>_<chrom>_<strand>_<start>_<end>
    def parse_locus_span(loc: str):
        parts = loc.split("_")
        # chrom could contain underscores? In GRCh38 primary assembly, chroms are chr1..chr22, chrX, chrY
        return parts[1], parts[2], int(parts[3]), int(parts[4])

    truth_gene_spans = defaultdict(lambda: [10**12, -1, "", ""])
    for tid, (chrom, strand, exons, gid) in truth_gtf.items():
        sp = truth_gene_spans[gid]
        sp[0] = min(sp[0], exons[0][0])
        sp[1] = max(sp[1], exons[-1][1])
        sp[2] = chrom
        sp[3] = strand

    locus_truth_reads = {}
    locus_truth_weight = {}
    for loc in idf["locus"].unique():
        lchrom, lstrand, ls, le = parse_locus_span(loc)
        tot_r = 0.0
        tot_w = 0.0
        for gid, (gs, ge, gchrom, gstrand) in truth_gene_spans.items():
            if gchrom == lchrom and gstrand == lstrand and not (ge < ls or gs > le):
                tot_r += float(gene_total_reads.get(gid, 0.0))
                tot_w += float(gene_total_weight.get(gid, 0.0))
        locus_truth_reads[loc] = tot_r
        locus_truth_weight[loc] = tot_w

    # 1. Inspect identified transcripts with computed intervals
    sel = idf[idf["in_selection"] == True].copy()
    id_rows = sel[sel["tier"] == "identified"].copy()
    id_comp = id_rows[id_rows["theta_lo"].notna() & id_rows["theta_hi"].notna()].copy()

    cov_reads_hits = 0
    cov_weight_hits = 0
    cov_n = 0
    widths = []
    strata_hits = defaultdict(lambda: [0, 0, []])  # [hits, total, widths]
    nonconv = int(id_comp["interval_nonconverged_fits"].sum())
    max_gap = float(id_comp["interval_max_optimality_gap"].max()) if len(id_comp) else 0.0
    statuses = id_rows["interval_status"].value_counts().to_dict()

    for _, row in id_comp.iterrows():
        chrom = str(row["chrom"])
        strand = str(row["strand"])
        ex = parse_identify_exons(str(row["exons"]))
        ic = introns_from_exons(ex, marlin_one_based)
        if not ic:
            continue
        matches = truth_by_chain.get((chrom, strand, ic), [])
        if not matches:
            continue
        loc = str(row["locus"])
        ltot_r = locus_truth_reads.get(loc, 0.0)
        ltot_w = locus_truth_weight.get(loc, 0.0)
        if ltot_r <= 0:
            continue
        # Sum true reads/weight of matching truth transcript(s) sharing this exact intron chain
        true_r = sum(m[2] for m in matches)
        true_w = sum(m[3] for m in matches)
        theta_true_r = true_r / ltot_r
        theta_true_w = true_w / ltot_w if ltot_w > 0 else theta_true_r
        lo = float(row["theta_lo"])
        hi = float(row["theta_hi"])
        # Note: theta in identify.tsv is normalized over locus (with noise mass 1 - sum(theta) if noise > 0).
        # Let's check both raw [lo, hi] against theta_true_r and theta_true_w!
        w = hi - lo
        widths.append(w)
        cov_n += 1
        hit_r = (lo <= theta_true_r <= hi)
        hit_w = (lo <= theta_true_w <= hi)
        if hit_r:
            cov_reads_hits += 1
        if hit_w:
            cov_weight_hits += 1
        bucket = "low (<50)" if true_r < 50 else ("mid (50-200)" if true_r <= 200 else "high (>200)")
        strata_hits[bucket][0] += int(hit_r)
        strata_hits[bucket][1] += 1
        strata_hits[bucket][2].append(w)

    # 2. Ambiguity families evaluation
    # Map (locus, path) -> (chrom, strand, ic)
    path_to_chain = {}
    for _, row in idf.iterrows():
        ex = parse_identify_exons(str(row["exons"]))
        ic = introns_from_exons(ex, marlin_one_based)
        path_to_chain[(str(row["locus"]), str(row["path"]))] = (str(row["chrom"]), str(row["strand"]), ic)

    rep_fams = fdf[fdf["reported"] == True].copy()
    n_fams_total = len(rep_fams)
    n_fams_multi = 0
    fam_sizes = []
    fam_contains_truth = 0
    fam_multi_contains_truth = 0
    fam_rep_is_truth = 0
    fam_cov_hits = 0
    fam_cov_n = 0
    fam_widths = []
    fam_nonconv = int(rep_fams["interval_nonconverged_fits"].sum()) if len(rep_fams) else 0

    for _, frow in rep_fams.iterrows():
        loc = str(frow["locus"])
        members = [m for m in str(frow["members"]).split(",") if m]
        fam_sizes.append(len(members))
        if len(members) > 1:
            n_fams_multi += 1
        matched_tids = {}
        for mp in members:
            key = path_to_chain.get((loc, mp))
            if key and key[2]:
                for m in truth_by_chain.get(key, []):
                    matched_tids[m[0]] = m[2]
        has_truth = len(matched_tids) > 0
        if has_truth:
            fam_contains_truth += 1
            if len(members) > 1:
                fam_multi_contains_truth += 1
        rep_key = path_to_chain.get((loc, str(frow["representative"])))
        if rep_key and rep_key[2] and truth_by_chain.get(rep_key):
            fam_rep_is_truth += 1
        if has_truth and pd.notna(frow["theta_lo"]) and pd.notna(frow["theta_hi"]):
            ltot_r = locus_truth_reads.get(loc, 0.0)
            if ltot_r > 0:
                true_sum_theta = sum(matched_tids.values()) / ltot_r
                lo = float(frow["theta_lo"])
                hi = float(frow["theta_hi"])
                fam_widths.append(hi - lo)
                fam_cov_n += 1
                if lo <= true_sum_theta <= hi:
                    fam_cov_hits += 1

    return {
        "dataset": ds,
        "wall_s": dt,
        "marlin_1based": marlin_one_based,
        "n_identified": len(id_rows),
        "n_id_computed": len(id_comp),
        "id_statuses": statuses,
        "id_nonconverged": nonconv,
        "id_max_opt_gap": max_gap,
        "id_matched_truth_n": cov_n,
        "id_cov95_reads": cov_reads_hits / cov_n if cov_n else float("nan"),
        "id_cov95_weight": cov_weight_hits / cov_n if cov_n else float("nan"),
        "id_median_width": float(np.median(widths)) if widths else float("nan"),
        "id_mean_width": float(np.mean(widths)) if widths else float("nan"),
        "strata": {k: (v[0] / v[1] if v[1] else 0.0, v[1], float(np.median(v[2])) if v[2] else 0.0) for k, v in strata_hits.items()},
        "n_fams_reported": n_fams_total,
        "n_fams_multi": n_fams_multi,
        "fam_mean_size": float(np.mean(fam_sizes)) if fam_sizes else 0.0,
        "fam_max_size": int(np.max(fam_sizes)) if fam_sizes else 0,
        "fam_containment": fam_contains_truth / n_fams_total if n_fams_total else float("nan"),
        "fam_multi_containment": fam_multi_contains_truth / n_fams_multi if n_fams_multi else float("nan"),
        "fam_rep_truth": fam_rep_is_truth / n_fams_total if n_fams_total else float("nan"),
        "fam_cov95_reads": fam_cov_hits / fam_cov_n if fam_cov_n else float("nan"),
        "fam_cov_n": fam_cov_n,
        "fam_median_width": float(np.median(fam_widths)) if fam_widths else float("nan"),
        "fam_nonconverged": fam_nonconv,
    }


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    results = []
    for ds in DATASETS:
        out_dir, dt = run_marlin_intervals(ds)
        res = evaluate_dataset(ds, out_dir, dt)
        results.append(res)
    (OUT / "summary.json").write_text(json.dumps(results, indent=2) + "\n")
    print("\n=== PROFILE-LIKELIHOOD INTERVALS & AMBIGUITY FAMILIES (HELD-OUT 180-GENE SIM) ===")
    for r in results:
        print(
            f"{r['dataset']:30s} | wall={r['wall_s']:5.1f}s | id={r['n_identified']:3d} (matched={r['id_matched_truth_n']:3d}, nonconv={r['id_nonconverged']}, max_gap={r['id_max_opt_gap']:.2e}) "
            f"| cov95(reads)={r['id_cov95_reads']:.4f} cov95(wt)={r['id_cov95_weight']:.4f} medW={r['id_median_width']:.4f}"
        )
        print(
            f"   families: rep={r['n_fams_reported']:3d} (multi={r['n_fams_multi']:2d}, mean_sz={r['fam_mean_size']:.2f}, max_sz={r['fam_max_size']}) "
            f"| contain={r['fam_containment']:.4f} (multi={r['fam_multi_containment']:.4f}) rep_truth={r['fam_rep_truth']:.4f} "
            f"| fam_cov95={r['fam_cov95_reads']:.4f} (n={r['fam_cov_n']}, medW={r['fam_median_width']:.4f}, nonconv={r['fam_nonconverged']})"
        )
        print(f"   strata: {r['strata']} | statuses={r['id_statuses']}")


if __name__ == "__main__":
    main()
