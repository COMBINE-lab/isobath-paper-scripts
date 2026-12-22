#!/usr/bin/env python3
"""4-sample biological SIRV multi-sample competitor benchmark.

Compares Marlin solve-cohort against:
  - Bambu 3.12.1 (native multi-sample discovery + quant)
  - IsoQuant 4.0.0 (Join & Call: native multi-BAM; Call & Join: per-sample + stringtie --merge)
  - StringTie 3.0.3 (Call & Join: per-sample + stringtie --merge; Join & Call: pooled BAM)
on the 4 LRGASP biological SIRV libraries (H1 & Endoderm x PacBio & ONT),
across Complete and 3x 40%-withheld annotations (1729, 2718, 31415).
"""
from __future__ import annotations

import json
import os
import subprocess
import time
from pathlib import Path

import pandas as pd

ROOT = Path("/scratch1/txp-discovery-recomb2027")
OUT = ROOT / "cache/revision_r4/sirv_cohort_competitors"
PY = ROOT / "env/mm/lr/bin/python"
SAMTOOLS = ROOT / "env/mm/lr/bin/samtools"
STRINGTIE3 = ROOT / "env/bin/stringtie"
BAMBU_RSCRIPT = ROOT / "env/mm/bambu/bin/Rscript"
ISOQUANT_LAUNCHER = ROOT / "scripts/revision_simulation_isoquant.py"
EVAL_GTF = ROOT / "python/eval_gtf.py"

GENOME = ROOT / "data/sirv/ref/grch38_sirv.fa"
ANN_DIR = ROOT / "experiments/revision_r1/biological_validation_preparation"
TRUTH_GTF = ANN_DIR / "sirv.truth.gtf"

SAMPLES = [
    ("h1_pb", ROOT / "data/validation_r1/alignments/h1_pacbio/sirv_standalone.bam", False),
    ("endo_pb", ROOT / "data/validation_r1/alignments/endoderm_pacbio/sirv_standalone.bam", False),
    ("h1_ont", ROOT / "data/validation_r1/alignments/h1_ont/sirv_standalone.bam", True),
    ("endo_ont", ROOT / "data/validation_r1/alignments/endoderm_ont/sirv_standalone.bam", True),
]

REGIMES = [
    ("complete", ANN_DIR / "complete.sirv.gtf"),
    ("withheld_1729", ANN_DIR / "withheld_1729.sirv.gtf"),
    ("withheld_2718", ANN_DIR / "withheld_2718.sirv.gtf"),
    ("withheld_31415", ANN_DIR / "withheld_31415.sirv.gtf"),
]

THREADS = 8


def base_env() -> dict[str, str]:
    env = os.environ.copy()
    env["PATH"] = f"{ROOT / 'env/mm/lr/bin'}:{ROOT / 'env/bin'}:{env.get('PATH', '')}"
    return env


def run_cmd(cmd: list, log_path: Path, env: dict | None = None) -> float:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    with open(log_path, "w") as lf:
        p = subprocess.run([str(c) for c in cmd], stdout=lf, stderr=subprocess.STDOUT, env=env or base_env())
    dt = time.perf_counter() - t0
    if p.returncode != 0:
        tail = log_path.read_text()[-1500:]
        raise RuntimeError(f"Command failed ({p.returncode}): {' '.join(map(str, cmd))}\n{tail}")
    return round(dt, 2)


def ensure_pooled_bam() -> Path:
    pooled = OUT / "pooled_all4.sirv.bam"
    if pooled.exists() and (OUT / "pooled_all4.sirv.bam.bai").exists():
        return pooled
    OUT.mkdir(parents=True, exist_ok=True)
    bams = [s[1] for s in SAMPLES]
    run_cmd([SAMTOOLS, "merge", "-f", "-@", str(THREADS), pooled] + bams, OUT / "samtools_merge.log")
    run_cmd([SAMTOOLS, "index", "-@", str(THREADS), pooled], OUT / "samtools_index.log")
    return pooled


def run_stringtie_single(bam: Path, ann: Path, out_gtf: Path, log_path: Path) -> Path:
    if out_gtf.exists() and out_gtf.stat().st_size > 0:
        return out_gtf
    out_gtf.parent.mkdir(parents=True, exist_ok=True)
    run_cmd([STRINGTIE3, "-L", "-p", str(THREADS), "-G", ann, "-o", out_gtf, bam], log_path)
    return out_gtf


def run_stringtie_merge(gtfs: list[Path], ann: Path, out_gtf: Path, log_path: Path) -> Path:
    if out_gtf.exists() and out_gtf.stat().st_size > 0:
        return out_gtf
    out_gtf.parent.mkdir(parents=True, exist_ok=True)
    lst = out_gtf.with_suffix(".list.txt")
    lst.write_text("\n".join(str(g) for g in gtfs) + "\n")
    run_cmd([STRINGTIE3, "--merge", "-G", ann, "-o", out_gtf, lst], log_path)
    return out_gtf


def run_isoquant(bams: list[Path], ann: Path, out_dir: Path, data_type: str) -> Path:
    out_gtf = out_dir / "OUT/OUT.transcript_models.gtf"
    if out_gtf.exists() and out_gtf.stat().st_size > 0:
        return out_gtf
    out_dir.mkdir(parents=True, exist_ok=True)
    env = base_env()
    cfg = out_dir / "cfg"
    home = out_dir / "home"
    cfg.mkdir(parents=True, exist_ok=True)
    home.mkdir(parents=True, exist_ok=True)
    env["TXP_ISOQUANT_CONFIG_DIR"] = str(cfg)
    env["HOME"] = str(home)
    env["XDG_CONFIG_HOME"] = str(cfg)
    cmd = [
        PY, ISOQUANT_LAUNCHER,
        "--reference", GENOME,
        "--bam", *[str(b) for b in bams],
        "--data_type", data_type,
        "--genedb", ann,
        "--complete_genedb",
        "--threads", str(THREADS),
        "-o", out_dir,
    ]
    run_cmd(cmd, out_dir / "isoquant.log", env=env)
    return out_gtf


def run_bambu_cohort(bams: list[Path], ann: Path, out_dir: Path) -> Path:
    out_gtf = out_dir / "bambu.expressed.gtf"
    if out_gtf.exists() and out_gtf.stat().st_size > 0:
        return out_gtf
    out_dir.mkdir(parents=True, exist_ok=True)
    rscript = out_dir / "bambu.R"
    reads_vec = "c(" + ", ".join(json.dumps(str(b)) for b in bams) + ")"
    rscript.write_text(
        "suppressMessages(library(bambu))\n"
        "suppressMessages(library(Rsamtools))\n"
        f"ann <- prepareAnnotations({json.dumps(str(ann))})\n"
        f"fa <- FaFile({json.dumps(str(GENOME))})\n"
        f"se <- bambu(reads={reads_vec}, annotations=ann, genome=fa, "
        f"ncore={THREADS}, discovery=TRUE, quant=TRUE, verbose=FALSE)\n"
        f"writeBambuOutput(se, path={json.dumps(str(out_dir))})\n"
    )
    run_cmd([BAMBU_RSCRIPT, rscript], out_dir / "bambu.log")
    # Multi-sample expressed filter: keep any transcript with total count > 0 across all 4 samples
    c = pd.read_csv(out_dir / "counts_transcript.txt", sep="\t")
    sample_cols = [col for col in c.columns if col not in ("TXNAME", "GENEID")]
    keep = set(c.loc[c[sample_cols].sum(axis=1) > 0, "TXNAME"])
    with open(out_dir / "extended_annotations.gtf") as fin, open(out_gtf, "w") as fout:
        for line in fin:
            if line.startswith("#"):
                continue
            a = line.split("\t")
            if len(a) < 9:
                continue
            tid = a[8].split('transcript_id "')[1].split('"')[0]
            if tid in keep:
                fout.write(line)
    return out_gtf


def score_gtf(pred_gtf: Path, ann_gtf: Path | None, tag: str) -> dict[str, float]:
    ev_dir = OUT / "evals"
    ev_dir.mkdir(parents=True, exist_ok=True)
    out_mono = ev_dir / f"{tag}.mono.tsv"
    out_me = ev_dir / f"{tag}.me.tsv"
    cmd_base = [PY, EVAL_GTF, "--truth", TRUTH_GTF, "--pred", f"m={pred_gtf}", "--end-tol", "50"]
    if ann_gtf is not None:
        cmd_base += ["--annotation", ann_gtf]
    run_cmd(cmd_base + ["--include-mono", "--out", out_mono], ev_dir / f"{tag}.mono.log")
    run_cmd(cmd_base + ["--out", out_me], ev_dir / f"{tag}.me.log")
    df_mono = pd.read_csv(out_mono, sep="\t")
    df_me = pd.read_csv(out_me, sep="\t")
    res = {
        "full50_f1": float(df_mono[df_mono.metric == "full"]["f1"].iloc[0]),
        "full50_prec": float(df_mono[df_mono.metric == "full"]["precision"].iloc[0]),
        "full50_rec": float(df_mono[df_mono.metric == "full"]["recall"].iloc[0]),
        "ic_f1": float(df_me[df_me.metric == "distinct_intron_chain"]["f1"].iloc[0]),
        "ic_rec": float(df_me[df_me.metric == "distinct_intron_chain"]["recall"].iloc[0]),
        "ic_prec": float(df_me[df_me.metric == "distinct_intron_chain"]["precision"].iloc[0]),
    }
    if ann_gtf is not None and "recall_novel" in df_me.columns:
        res["withheld_ic_rec"] = float(df_me[df_me.metric == "intron_chain"]["recall_novel"].iloc[0])
        res["withheld_ic_prec"] = float(df_me[df_me.metric == "intron_chain"]["prec_novel"].iloc[0])
        res["withheld_all_rec"] = float(df_mono[df_mono.metric == "intron_chain"]["recall_novel"].iloc[0])
        res["withheld_all_prec"] = float(df_mono[df_mono.metric == "intron_chain"]["prec_novel"].iloc[0])
    return res


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    pooled_bam = ensure_pooled_bam()
    all_bams = [s[1] for s in SAMPLES]

    # Run competitors across all 4 regimes
    method_gtfs: dict[str, dict[str, Path]] = {
        "bambu_multi": {},
        "isoquant_join_call": {},
        "isoquant_call_join": {},
        "stringtie3_call_join": {},
        "stringtie3_join_call": {},
    }

    for rname, ann_gtf in REGIMES:
        print(f"=== Regime: {rname} ===", flush=True)
        rdir = OUT / rname

        # 1. Bambu native multi-sample
        print("  Running Bambu multi-sample...", flush=True)
        method_gtfs["bambu_multi"][rname] = run_bambu_cohort(all_bams, ann_gtf, rdir / "bambu_multi")

        # 2. StringTie3 Join & Call (pooled BAM)
        print("  Running StringTie3 Join & Call (pooled)...", flush=True)
        method_gtfs["stringtie3_join_call"][rname] = run_stringtie_single(
            pooled_bam, ann_gtf, rdir / "stringtie3_join_call/stringtie3.gtf", rdir / "stringtie3_join_call/st3.log"
        )

        # 3. StringTie3 Call & Join (per-sample + stringtie --merge)
        print("  Running StringTie3 Call & Join (--merge)...", flush=True)
        st_singles = []
        for sname, sbam, _ in SAMPLES:
            g = run_stringtie_single(
                sbam, ann_gtf, rdir / f"stringtie3_single/{sname}.gtf", rdir / f"stringtie3_single/{sname}.log"
            )
            st_singles.append(g)
        method_gtfs["stringtie3_call_join"][rname] = run_stringtie_merge(
            st_singles, ann_gtf, rdir / "stringtie3_call_join/merged.gtf", rdir / "stringtie3_call_join/merge.log"
        )

        # 4. IsoQuant Join & Call (multi-BAM)
        print("  Running IsoQuant Join & Call (multi-BAM)...", flush=True)
        method_gtfs["isoquant_join_call"][rname] = run_isoquant(
            all_bams, ann_gtf, rdir / "isoquant_join_call", data_type="nanopore"
        )

        # 5. IsoQuant Call & Join (per-sample with native data_type + stringtie --merge)
        print("  Running IsoQuant Call & Join (per-sample + merge)...", flush=True)
        iq_singles = []
        for sname, sbam, is_ont in SAMPLES:
            dt = "nanopore" if is_ont else "pacbio_ccs"
            g = run_isoquant([sbam], ann_gtf, rdir / f"isoquant_single/{sname}", data_type=dt)
            iq_singles.append(g)
        method_gtfs["isoquant_call_join"][rname] = run_stringtie_merge(
            iq_singles, ann_gtf, rdir / "isoquant_call_join/merged.gtf", rdir / "isoquant_call_join/merge.log"
        )

    # Also evaluate existing Marlin runs with the exact same evaluator
    marlin_dir = ROOT / "cache/revision_r4/ws4/sirv_cohort"
    marlin_sets = {
        "marlin_single_h1_ont": lambda r: marlin_dir / f"single_h1_ont_{r}.lambda64.g0.gtf",
        "marlin_single_endo_ont": lambda r: marlin_dir / f"single_endoderm_ont_{r}.lambda64.g0.gtf",
        "marlin_cohort_ont2": lambda r: marlin_dir / f"cohort_ont2_l256_{r}.gtf",
        "marlin_cohort_pb2": lambda r: marlin_dir / f"cohort_pb2_{r}.gtf",
        "marlin_cohort_all4_l256": lambda r: marlin_dir / f"cohort_all4_l256_{r}.gtf",
        "marlin_cohort_all4_l64": lambda r: marlin_dir / f"cohort_all4_{r}.gtf",
    }
    for mname, fn in marlin_sets.items():
        method_gtfs[mname] = {rname: fn(rname) for rname, _ in REGIMES}

    rows = []
    for mname, rmap in method_gtfs.items():
        comp = score_gtf(rmap["complete"], None, f"{mname}_complete")
        w_scores = []
        for seed in ["1729", "2718", "31415"]:
            rname = f"withheld_{seed}"
            ann = ANN_DIR / f"withheld_{seed}.sirv.gtf"
            w_scores.append(score_gtf(rmap[rname], ann, f"{mname}_{rname}"))
        row = {
            "method": mname,
            "comp_full50_f1": comp["full50_f1"],
            "comp_ic_f1": comp["ic_f1"],
            "comp_full50_rec": comp["full50_rec"],
            "comp_full50_prec": comp["full50_prec"],
            "withheld_full50_f1": sum(s["full50_f1"] for s in w_scores) / 3.0,
            "withheld_ic_rec": sum(s["withheld_ic_rec"] for s in w_scores) / 3.0,
            "withheld_ic_prec": sum(s["withheld_ic_prec"] for s in w_scores) / 3.0,
            "withheld_all_rec": sum(s["withheld_all_rec"] for s in w_scores) / 3.0,
        }
        rows.append(row)

    df = pd.DataFrame(rows)
    out_tsv = OUT / "summary.tsv"
    df.to_csv(out_tsv, sep="\t", index=False, float_format="%.4f")
    print("\n=== 4-SAMPLE BIOLOGICAL SIRV COHORT SUMMARY ===")
    print(df.to_string(index=False, float_format=lambda x: f"{x:.4f}"))


if __name__ == "__main__":
    main()
