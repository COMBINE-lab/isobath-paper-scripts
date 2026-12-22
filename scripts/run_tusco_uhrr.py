#!/usr/bin/env python3
"""Run and evaluate TUSCO (standard + TUSCO-novel) on 3-platform Human UHRR.

Implements the exact metric definitions from SQANTI3's official TUSCO_report.R
(Liu, Conesa et al., Nature Communications 17:5654, 2026) over the 46 universal
single-isoform human genes in tusco_human.tsv.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path("/scratch1/txp-discovery-recomb2027")
TUSCO_DIR = ROOT / "cache/revision_r4/tusco"
TUSCO_TSV = TUSCO_DIR / "tusco_human.tsv"
ANN_GTF = ROOT / "data/wtc11/annotation.gtf"
GENOME_FA = ROOT / "data/refs/GRCh38.primary_assembly.genome.fa"
MARLIN_BIN = ROOT / "cache/cargo-target-r4/release/marlin"
STRINGTIE_BIN = ROOT / "env/bin/stringtie"
SAMTOOLS_BIN = ROOT / "env/mm/lr/bin/samtools"
ISOQUANT_PY = ROOT / "env/src/IsoQuant/isoquant.py"
ISOQUANT_PYTHON = ROOT / "env/mm/lr/bin/python"

SAMPLES = {
    "ont_r10": {
        "bam": ROOT / "data/modern_uhrr/ont_r10_cdna/uhrr_cdna_rep1.bam",
        "marlin_plat": "ont",
        "iq_dtype": "nanopore",
        "guided_marlin_gtf": ROOT / "cache/revision_r4/r4_1_dev/val_uhrr/ont_r10_rep1.lambda64.g0-rep.gtf",
        "guided_st3_gtf": ROOT / "cache/revision_r4/ws5/modern_uhrr/ont_r10_cdna/stringtie3_rep1.gtf",
    },
    "ont_rna004": {
        "bam": ROOT / "data/modern_uhrr/ont_rna004/uhrr_rna004_rep1.bam",
        "marlin_plat": "ont",
        "iq_dtype": "nanopore",
        "guided_marlin_gtf": ROOT / "cache/revision_r4/r4_1_dev/val_uhrr/ont_rna004.lambda64.g0-rep.gtf",
        "guided_st3_gtf": ROOT / "cache/revision_r4/ws5/modern_uhrr/ont_rna004/stringtie3_rep1.gtf",
    },
    "pb_kinnex": {
        "bam": ROOT / "data/modern_uhrr/pb_kinnex/uhrr_kinnex_rep1.aln.bam",
        "marlin_plat": "pacbio",
        "iq_dtype": "pacbio_ccs",
        "guided_marlin_gtf": ROOT / "cache/revision_r4/r4_1_dev/val_uhrr/pb_kinnex_rep1.lambda64.g0-rep.gtf",
        "guided_st3_gtf": ROOT / "cache/revision_r4/ws5/modern_uhrr/pb_kinnex/stringtie3_rep1.gtf",
    },
}


def parse_attrs(attr_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in attr_str.strip().rstrip(";").split(";"):
        item = item.strip()
        if not item:
            continue
        parts = item.split(" ", 1)
        if len(parts) == 2:
            out[parts[0]] = parts[1].strip('"')
    return out


def load_tusco_genes() -> dict[str, tuple[str, str]]:
    genes: dict[str, tuple[str, str]] = {}
    with open(TUSCO_TSV) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.strip().split("\t")
            genes[p[0].split(".")[0]] = (p[1].split(".")[0], p[2])
    return genes


def load_gtf_transcripts(gtf_path: Path) -> dict[str, dict]:
    txs: dict[str, dict] = {}
    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "exon":
                continue
            attrs = parse_attrs(p[8])
            tid = attrs.get("transcript_id")
            if not tid:
                continue
            rec = txs.get(tid)
            if rec is None:
                rec = {
                    "tid": tid,
                    "gid": attrs.get("gene_id", "").split(".")[0],
                    "chrom": p[0],
                    "strand": p[6],
                    "exons": [],
                }
                txs[tid] = rec
            rec["exons"].append((int(p[3]), int(p[4])))
    for rec in txs.values():
        rec["exons"].sort()
        ex = rec["exons"]
        rec["start"] = ex[0][0]
        rec["end"] = ex[-1][1]
        rec["introns"] = tuple((ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1))
    return txs


def run_cmd(cmd: list[str], env: dict[str, str] | None = None) -> None:
    print("[RUN]", " ".join(str(c) for c in cmd), flush=True)
    subprocess.run(cmd, check=True, env=env)


def prepare_tusco_inputs(tusco_genes: dict[str, tuple[str, str]]) -> dict[str, dict]:
    """Build masked GTF, TUSCO reference structures, padded BED, and region BAMs/GTFs."""
    TUSCO_DIR.mkdir(parents=True, exist_ok=True)
    masked_gtf = TUSCO_DIR / "annotation_minus_tusco.gtf"
    tusco_ref_txs: dict[str, dict] = {}
    regions: list[tuple[str, int, int, str]] = []

    if not masked_gtf.exists():
        with open(ANN_GTF) as fin, open(masked_gtf, "w") as fout:
            for line in fin:
                if line.startswith("#"):
                    fout.write(line)
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 9:
                    continue
                attrs = parse_attrs(p[8])
                gid = attrs.get("gene_id", "").split(".")[0]
                if gid in tusco_genes:
                    continue
                fout.write(line)

    # Extract TUSCO reference transcript models
    with open(ANN_GTF) as fin:
        for line in fin:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "exon":
                continue
            attrs = parse_attrs(p[8])
            gid = attrs.get("gene_id", "").split(".")[0]
            if gid not in tusco_genes:
                continue
            rec = tusco_ref_txs.setdefault(
                gid,
                {
                    "gid": gid,
                    "tid": tusco_genes[gid][0],
                    "symbol": tusco_genes[gid][1],
                    "chrom": p[0],
                    "strand": p[6],
                    "exons": [],
                },
            )
            rec["exons"].append((int(p[3]), int(p[4])))

    for gid, rec in tusco_ref_txs.items():
        rec["exons"].sort()
        ex = rec["exons"]
        rec["start"] = ex[0][0]
        rec["end"] = ex[-1][1]
        rec["introns"] = tuple((ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1))
        pad = 50_000
        regions.append((rec["chrom"], max(0, rec["start"] - pad), rec["end"] + pad, gid))

    # Merge overlapping regions per chromosome
    by_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for chrom, s, e, _ in regions:
        by_chrom[chrom].append((s, e))
    merged_regions: list[tuple[str, int, int]] = []
    for chrom in sorted(by_chrom):
        ivs = sorted(by_chrom[chrom])
        cs, ce = ivs[0]
        for s, e in ivs[1:]:
            if s <= ce:
                ce = max(ce, e)
            else:
                merged_regions.append((chrom, cs, ce))
                cs, ce = s, e
        merged_regions.append((chrom, cs, ce))

    bed_path = TUSCO_DIR / "tusco_padded50k.bed"
    with open(bed_path, "w") as f:
        for chrom, s, e in merged_regions:
            f.write(f"{chrom}\t{s}\t{e}\n")

    # Build region-filtered GTFs for fast exact IsoQuant runs
    reg_guided_gtf = TUSCO_DIR / "annotation_tusco_regions_guided.gtf"
    reg_masked_gtf = TUSCO_DIR / "annotation_tusco_regions_masked.gtf"
    if not reg_guided_gtf.exists() or not reg_masked_gtf.exists():
        reg_by_c: dict[str, list[tuple[int, int]]] = defaultdict(list)
        for chrom, s, e in merged_regions:
            reg_by_c[chrom].append((s, e))
        with open(ANN_GTF) as fin, open(reg_guided_gtf, "w") as fg, open(reg_masked_gtf, "w") as fm:
            for line in fin:
                if line.startswith("#"):
                    fg.write(line)
                    fm.write(line)
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 9:
                    continue
                chrom = p[0]
                if chrom not in reg_by_c:
                    continue
                s, e = int(p[3]), int(p[4])
                if not any(s <= re_ and e >= rs for rs, re_ in reg_by_c[chrom]):
                    continue
                fg.write(line)
                gid = parse_attrs(p[8]).get("gene_id", "").split(".")[0]
                if gid not in tusco_genes:
                    fm.write(line)

    # Slice BAMs to TUSCO padded regions for IsoQuant
    for name, cfg in SAMPLES.items():
        sub_bam = TUSCO_DIR / f"{name}.tusco_regions.bam"
        if not sub_bam.exists():
            run_cmd([str(SAMTOOLS_BIN), "view", "-@", "8", "-b", "-L", str(bed_path), "-o", str(sub_bam), str(cfg["bam"])])
            run_cmd([str(SAMTOOLS_BIN), "index", "-@", "8", str(sub_bam)])

    return tusco_ref_txs


def run_tools() -> dict[str, dict[str, Path]]:
    """Run missing guided IsoQuant and full TUSCO-novel Marlin/StringTie3/IsoQuant."""
    masked_gtf = TUSCO_DIR / "annotation_minus_tusco.gtf"
    reg_guided_gtf = TUSCO_DIR / "annotation_tusco_regions_guided.gtf"
    reg_masked_gtf = TUSCO_DIR / "annotation_tusco_regions_masked.gtf"

    env = os.environ.copy()
    fake_home = TUSCO_DIR / "home"
    (fake_home / ".config").mkdir(parents=True, exist_ok=True)
    env["HOME"] = str(fake_home)
    env["XDG_CONFIG_HOME"] = str(fake_home / ".config")
    env["PATH"] = f"{ROOT}/env/bin:{ROOT}/env/mm/lr/bin:{env.get('PATH', '')}"

    outputs: dict[str, dict[str, Path]] = {"guided": {}, "novel": {}}

    # Record existing full-genome guided runs for Marlin R4.1 & StringTie3
    for name, cfg in SAMPLES.items():
        outputs["guided"][f"marlin_{name}"] = cfg["guided_marlin_gtf"]
        outputs["guided"][f"stringtie3_{name}"] = cfg["guided_st3_gtf"]
    outputs["guided"]["marlin_cohort_3plat"] = ROOT / "cache/revision_r4/r4_1_dev/val_uhrr/cohort_3plat.gtf"

    # Guided IsoQuant 4.0.0 on the 46 TUSCO padded regions (exact per-cluster equivalence)
    for name, cfg in SAMPLES.items():
        iq_dir = TUSCO_DIR / f"iq_guided_{name}"
        iq_gtf = iq_dir / "OUT" / "OUT.transcript_models.gtf"
        if not iq_gtf.exists():
            run_cmd(
                [
                    str(ISOQUANT_PYTHON),
                    str(ISOQUANT_PY),
                    "--reference", str(GENOME_FA),
                    "--genedb", str(reg_guided_gtf),
                    "--complete_genedb",
                    "--bam", str(TUSCO_DIR / f"{name}.tusco_regions.bam"),
                    "--data_type", cfg["iq_dtype"],
                    "--threads", "16",
                    "-o", str(iq_dir),
                ],
                env=env,
            )
        outputs["guided"][f"isoquant_{name}"] = iq_gtf

    # TUSCO-novel: Full-genome Marlin R4.1 (build-loci + solve-loci + 3-plat solve-cohort)
    novel_loci_paths: list[tuple[str, Path]] = []
    for name, cfg in SAMPLES.items():
        loci_gz = TUSCO_DIR / f"marlin_novel_{name}.loci.jsonl.gz"
        if not loci_gz.exists():
            run_cmd(
                [
                    str(MARLIN_BIN), "--threads", "16", "build-loci",
                    "--bam", str(cfg["bam"]),
                    "--gtf", str(masked_gtf),
                    "--genome", str(GENOME_FA),
                    "--platform", cfg["marlin_plat"],
                    "--end-anchor", "bayes",
                    "--seq-meta", "true",
                    "--discover-novel-loci", "true",
                    "--out", str(loci_gz),
                    "--stats", str(TUSCO_DIR / f"marlin_novel_{name}.stats.tsv"),
                    "--force",
                ],
                env=env,
            )
        novel_loci_paths.append((name, loci_gz))

        out_prefix = TUSCO_DIR / f"marlin_novel_{name}"
        out_gtf = TUSCO_DIR / f"marlin_novel_{name}.lambda64.g0-rep.gtf"
        if not out_gtf.exists():
            run_cmd(
                [
                    str(MARLIN_BIN), "--threads", "16", "solve-loci",
                    "--loci", str(loci_gz),
                    "--platform", cfg["marlin_plat"],
                    "--end-anchor", "bayes",
                    "--bayes-target", "adaptive",
                    "--phase-junction-pairs", "true",
                    "--catalog-tier", "off",
                    "--novel-prior", "embedded-r4",
                    "--out", str(out_prefix),
                    "--force",
                ],
                env=env,
            )
        outputs["novel"][f"marlin_{name}"] = out_gtf

    # 3-platform TUSCO-novel cohort
    cohort_prefix = TUSCO_DIR / "marlin_novel_cohort_3plat"
    cohort_gtf = TUSCO_DIR / "marlin_novel_cohort_3plat.gtf"
    if not cohort_gtf.exists():
        run_cmd(
            [
                str(MARLIN_BIN), "--threads", "16", "solve-cohort",
                "--loci", ",".join([
                    str(TUSCO_DIR / "marlin_novel_pb_kinnex.loci.jsonl.gz"),
                    str(TUSCO_DIR / "marlin_novel_ont_r10.loci.jsonl.gz"),
                    str(TUSCO_DIR / "marlin_novel_ont_rna004.loci.jsonl.gz"),
                ]),
                "--names", "pb_kinnex,ont_r10_cdna,ont_rna004",
                "--novel-prior", "embedded-r4",
                "--out", str(cohort_prefix),
                "--force",
            ],
            env=env,
        )
    outputs["novel"]["marlin_cohort_3plat"] = cohort_gtf

    # TUSCO-novel: Full-genome StringTie3
    for name, cfg in SAMPLES.items():
        st_gtf = TUSCO_DIR / f"stringtie3_novel_{name}.gtf"
        if not st_gtf.exists():
            run_cmd(
                [
                    str(STRINGTIE_BIN), "-L",
                    "-G", str(masked_gtf),
                    "-p", "16",
                    "-o", str(st_gtf),
                    str(cfg["bam"]),
                ],
                env=env,
            )
        outputs["novel"][f"stringtie3_{name}"] = st_gtf

    # TUSCO-novel: IsoQuant 4.0.0 on the 46 TUSCO padded regions (default + report_novel_unspliced)
    for name, cfg in SAMPLES.items():
        iq_dir = TUSCO_DIR / f"iq_novel_{name}"
        iq_gtf = iq_dir / "OUT" / "OUT.transcript_models.gtf"
        if not iq_gtf.exists():
            run_cmd(
                [
                    str(ISOQUANT_PYTHON),
                    str(ISOQUANT_PY),
                    "--reference", str(GENOME_FA),
                    "--genedb", str(reg_masked_gtf),
                    "--complete_genedb",
                    "--report_novel_unspliced", "true",
                    "--bam", str(TUSCO_DIR / f"{name}.tusco_regions.bam"),
                    "--data_type", cfg["iq_dtype"],
                    "--threads", "16",
                    "-o", str(iq_dir),
                ],
                env=env,
            )
        outputs["novel"][f"isoquant_{name}"] = iq_gtf

    return outputs


def is_contiguous_subtuple(sub: tuple, full: tuple) -> bool:
    if not sub or len(sub) >= len(full):
        return False
    n = len(sub)
    for i in range(len(full) - n + 1):
        if full[i : i + n] == sub:
            return True
    return False


def classify_against_ref(pred: dict, ref: dict, end_tol: int = 50) -> tuple[str, bool]:
    """Classify a predicted transcript overlapping a single-isoform TUSCO reference gene.

    Returns (structural_category, is_reference_match) matching SQANTI3's TUSCO_report.R:
    - reference_match (RM): exact intron chain (or both mono-exon) AND |dTSS|<=50 and |dTES|<=50
    - full-splice_match (FSM): exact intron chain (multi-exon) or both mono-exon
    - incomplete-splice_match (ISM): strict contiguous subchain of ref introns
      (or mono-exon completely inside a multi-exon ref's exon? SQANTI3 calls single-exon inside multi-exon 'genic' unless mono-exon ref)
    - novel_in_catalog (NIC): multi-exon whose donor/acceptor splice sites are all in ref, but novel intron combination
    - novel_not_in_catalog (NNC): multi-exon with at least one splice site not in ref
    - genic: mono-exon overlapping multi-exon ref, or multi-exon overlapping mono-exon ref
    """
    ref_introns = ref["introns"]
    pred_introns = pred["introns"]
    d_start = abs(pred["start"] - ref["start"])
    d_end = abs(pred["end"] - ref["end"])
    ends_ok = (d_start <= end_tol) and (d_end <= end_tol)

    if len(ref_introns) == 0:
        if len(pred_introns) == 0:
            return ("full-splice_match", ends_ok)
        else:
            return ("novel_not_in_catalog", False)

    # Multi-exon reference
    if len(pred_introns) == 0:
        return ("genic", False)
    if pred_introns == ref_introns:
        return ("full-splice_match", ends_ok)
    if is_contiguous_subtuple(pred_introns, ref_introns):
        return ("incomplete-splice_match", False)

    ref_sites = set()
    for a, b in ref_introns:
        ref_sites.add(a)
        ref_sites.add(b)
    pred_sites = set()
    for a, b in pred_introns:
        pred_sites.add(a)
        pred_sites.add(b)
    if pred_sites.issubset(ref_sites):
        return ("novel_in_catalog", False)
    return ("novel_not_in_catalog", False)


def evaluate_tusco(gtf_path: Path, tusco_refs: dict[str, dict], subset: str = "all") -> dict:
    """Evaluate a GTF using exact SQANTI3 TUSCO_report.R formulas."""
    if subset == "multi":
        refs = {g: r for g, r in tusco_refs.items() if len(r["introns"]) > 0}
    elif subset == "mono":
        refs = {g: r for g, r in tusco_refs.items() if len(r["introns"]) == 0}
    else:
        refs = tusco_refs

    by_cs: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for r in refs.values():
        by_cs[(r["chrom"], r["strand"])].append(r)

    preds = load_gtf_transcripts(gtf_path)
    # Match predicted transcripts to overlapping same-strand TUSCO genes
    # (exact match to SQANTI3 gene assignment)
    records = []
    for pred in preds.values():
        cands = by_cs.get((pred["chrom"], pred["strand"]), [])
        if not cands:
            continue
        for ref in cands:
            # Exonic overlap check (same strand)
            ov = 0
            for ps, pe in pred["exons"]:
                for rs, re_ in ref["exons"]:
                    if ps <= re_ and pe >= rs:
                        ov += min(pe, re_) - max(ps, rs) + 1
            if ov > 0:
                cat, is_rm = classify_against_ref(pred, ref, end_tol=50)
                records.append((pred["tid"], ref["gid"], cat, is_rm))

    rTUSCO = len(refs)
    n_total = len(records)
    tp_recs = [r for r in records if r[3]]
    tp_genes = {r[1] for r in tp_recs}
    ptp_recs = [r for r in records if (r[2] in ("full-splice_match", "incomplete-splice_match") and r[1] not in tp_genes)]
    fp_recs = [r for r in records if r[2] in ("novel_in_catalog", "novel_not_in_catalog", "genic", "fusion")]
    fsm_ism_count = sum(1 for r in records if r[2] in ("full-splice_match", "incomplete-splice_match"))
    fsm_genes = {r[1] for r in records if r[2] == "full-splice_match"}
    unique_tp_ptp_genes = tp_genes | {r[1] for r in ptp_recs}

    sn = len(tp_genes) / rTUSCO if rTUSCO else 0.0
    fsm_sn = len(fsm_genes) / rTUSCO if rTUSCO else 0.0
    pdr = len(unique_tp_ptp_genes) / rTUSCO if rTUSCO else 0.0
    nr_pre = len(tp_recs) / n_total if n_total else 0.0
    r_pre = (len(tp_recs) + len(ptp_recs)) / n_total if n_total else 0.0
    fdr = (n_total - len(tp_recs)) / n_total if n_total else 0.0
    false_det = len(fp_recs) / n_total if n_total else 0.0
    redundancy = fsm_ism_count / len(unique_tp_ptp_genes) if unique_tp_ptp_genes else 0.0
    nr_f1 = (2 * sn * nr_pre / (sn + nr_pre)) if (sn + nr_pre) > 0 else 0.0

    return {
        "rTUSCO": rTUSCO,
        "n_calls": n_total,
        "TP_RM": len(tp_recs),
        "TP_genes": len(tp_genes),
        "FSM_genes": len(fsm_genes),
        "PTP": len(ptp_recs),
        "FP_struct": len(fp_recs),
        "Sn": round(sn * 100, 2),
        "FSM_Sn": round(fsm_sn * 100, 2),
        "nrPre": round(nr_pre * 100, 2),
        "nrF1": round(nr_f1 * 100, 2),
        "rPre": round(r_pre * 100, 2),
        "PDR": round(pdr * 100, 2),
        "FDR": round(fdr * 100, 2),
        "FalseDet": round(false_det * 100, 2),
        "Redundancy": round(redundancy, 3),
    }


def main() -> None:
    tusco_genes = load_tusco_genes()
    tusco_refs = prepare_tusco_inputs(tusco_genes)
    outputs = run_tools()

    results = {}
    rows = []
    for mode in ("guided", "novel"):
        results[mode] = {}
        for label, gtf_path in sorted(outputs[mode].items()):
            res_all = evaluate_tusco(gtf_path, tusco_refs, "all")
            res_me = evaluate_tusco(gtf_path, tusco_refs, "multi")
            res_mono = evaluate_tusco(gtf_path, tusco_refs, "mono")
            results[mode][label] = {"all": res_all, "multi": res_me, "mono": res_mono}
            rows.append((mode, label, "all", res_all))
            rows.append((mode, label, "multi", res_me))

    with open(TUSCO_DIR / "tusco_summary.json", "w") as f:
        json.dump(results, f, indent=2)

    header = ["mode", "run", "subset", "rTUSCO", "n_calls", "TP_genes", "FSM_genes", "FP_struct", "Sn%", "FSM_Sn%", "nrPre%", "nrF1%", "rPre%", "PDR%", "FDR%", "FalseDet%", "Redundancy"]
    lines = ["\t".join(header)]
    for mode, label, subset, m in rows:
        lines.append("\t".join(str(x) for x in [
            mode, label, subset, m["rTUSCO"], m["n_calls"], m["TP_genes"], m["FSM_genes"],
            m["FP_struct"], m["Sn"], m["FSM_Sn"], m["nrPre"], m["nrF1"], m["rPre"],
            m["PDR"], m["FDR"], m["FalseDet"], m["Redundancy"]
        ]))
    (TUSCO_DIR / "tusco_summary.tsv").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
