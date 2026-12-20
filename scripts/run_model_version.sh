#!/bin/bash
# Rebuild the release binary and rerun the oracle (build-loci + solve-loci + evaluation) on PacBio
# and ONT with the current code, archiving the previous outputs as oracle_<tag>/eval_<tag>.
# Usage: run_model_version.sh <prev_tag> [extra solve-loci args]
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
PREV=$1; shift || true
while pgrep -x isobath > /dev/null || pgrep -f "^(uv |[^ ]*python[0-9.]* )[^|]*gate1b_report\.py" > /dev/null; do sleep 30; done
cargo build -q --release 2>&1 | grep -E "^error" -A6 | head && true
GT=data/lrgasp/human_simulation/ground_truth; GENOME=data/refs/GRCh38.primary_assembly.genome.fa
for DS in pacbio ont; do
  E=experiments/gate_minus1B/$DS
  if [ $DS = pacbio ]; then BAM=data/lrgasp/human_simulation/aln/human.PacBio.sim.splice_hq_ub.bam; else BAM=data/lrgasp/human_simulation/aln/human.ONT.sim.splice_ub.bam; fi
  mkdir -p $E/eval_$PREV && cp $E/eval/*.tsv $E/eval_$PREV/ 2>/dev/null || true
  rm -rf $E/oracle_$PREV && mkdir -p $E/oracle_$PREV && mv $E/oracle/* $E/oracle_$PREV/ 2>/dev/null || true
  echo "=== $DS $(date -Is)"
  RUST_LOG=info $CARGO_TARGET_DIR/release/isobath build-loci --bam $BAM --gtf data/refs/gencode.v38.basic.annotation.gtf.gz --genome $GENOME --out $E/oracle/loci.jsonl --stats $E/oracle/loci.stats.tsv 2>&1 | grep -oE "built [0-9]+ loci.*"
  $CARGO_TARGET_DIR/release/isobath check-truth --loci $E/oracle/loci.jsonl --truth-gtf $GT/truth_expressed.gtf --out $E/oracle/truthcheck.tsv
  RUST_LOG=info $CARGO_TARGET_DIR/release/isobath solve-loci --loci $E/oracle/loci.jsonl --out $E/oracle/solve --lambda 0.5,1,2,4,8 --export-problems 100 --noise-model uniform --lambda-junction 1.0 "$@" 2>&1 | grep -oE "end model.*|background weight.*" | cut -c1-200
  awk -F'\t' 'NR>1 && $4>1 {n++; if($8=="true")g++; if($1 ~ /ENSMUST/){nn++; if($8=="true")ng++}} END{printf "multi-exon truth in_graph %.3f; novel in_graph %.3f\n", g/n, ng/nn}' $E/oracle/truthcheck.tsv
  awk -F'\t' 'NR>1{n++; if($3=="true")s++} END{print "loci",n,"skipped(path cap)",s}' $E/oracle/solve.loci.tsv
  for f in $E/oracle/solve.lambda8.*.gtf; do echo "$(basename $f) $(grep -c $'\ttranscript\t' $f)"; done
  (cd python && uv run python gate1b_report.py --exp ../$E --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz > ../$E/eval/report_latest.log 2>&1; uv run python - <<PY
import pandas as pd
pd.set_option("display.width",200)
E="../$E/eval"
s=pd.read_csv(f"{E}/summary.tsv",sep="\t")
keep=~s.method.str.contains(r"lambda(0\.5|1)\.")
for metric in ["intron_chain","full"]:
    d=s[(s.split=="heldout")&(s.metric==metric)&keep][["method","n_pred","tp_pred","tp_truth","precision","recall","f1"]].sort_values("f1",ascending=False)
    print(f"== $DS heldout / {metric}"); print(d.to_string(index=False))
pt=pd.read_csv(f"{E}/eval_heldout.per_truth.tsv",sep="\t"); pt["novel"]=pt.transcript.str.startswith("ENSMUST")
print(pt[~pt.method.str.contains(r"lambda(0\.5|1)\.")].groupby(["method","novel"]).recovered_ic.mean().unstack().round(3).to_string())
st=pd.read_csv(f"{E}/strata.tsv",sep="\t")
print(st[(st.split=="heldout")&(~st.method.str.contains(r"lambda(0\.5|1)\."))].pivot_table(index="method",columns="stratum",values="recall_ic").round(3).to_string())
PY
  )
done
bash scripts/gate_minus1C_oracle_rerun.sh 2>&1 | tail -3
