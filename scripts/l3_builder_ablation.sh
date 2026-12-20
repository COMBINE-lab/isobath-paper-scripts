#!/bin/bash
# Builder ablation: rebuild loci with builder options on the main BAMs and on the read-depleted
# BAMs, run the layer, evaluate (held-out panel; depleted-isoform rate).
# Usage: [ISOBATH=...] l3_builder_ablation.sh <tag> [build-loci args...]
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT
TAG=$1; shift || true
TX=${ISOBATH:-$CARGO_TARGET_DIR/release/isobath}
GT=data/lrgasp/human_simulation/ground_truth; GENOME=data/refs/GRCh38.primary_assembly.genome.fa
GTF=data/refs/gencode.v38.basic.annotation.gtf.gz
while pgrep -x isobath > /dev/null || pgrep -f "^(uv |[^ ]*python[0-9.]* )[^|]*gate1b_report\.py" > /dev/null; do sleep 30; done
for DS in ${DATASETS:-ont pacbio}; do
  if [ $DS = ont ]; then BAM=data/lrgasp/human_simulation/aln/human.ONT.sim.splice_ub.bam; else BAM=data/lrgasp/human_simulation/aln/human.PacBio.sim.splice_hq_ub.bam; fi
  for KIND in main sparsify; do
    if [ $KIND = main ]; then E=experiments/gate_minus1B/$DS; B=$BAM; else E=experiments/controls/sparsify/$DS; B=$E/reads.bam; fi
    P=$E/builder_$TAG; rm -rf $P && mkdir -p $P/oracle $P/eval
    ln -s ../truth_support.tsv $P/truth_support.tsv; ln -s ../baselines $P/baselines
    [ -e $E/targets.txt ] && ln -s ../targets.txt $P/targets.txt
    echo "=== $DS $KIND builder_$TAG $(date -Is) args: $*"
    RUST_LOG=info $TX build-loci --bam $B --gtf $GTF --genome $GENOME --out $P/oracle/loci.jsonl --stats $P/oracle/loci.stats.tsv "$@" 2>&1 | grep -oE "built [0-9]+ loci.*"
    $TX check-truth --loci $P/oracle/loci.jsonl --truth-gtf $GT/truth_expressed.gtf --out $P/oracle/truthcheck.tsv
    awk -F'\t' 'NR>1 && $4>1 {n++; if($8=="true")g++; if($1 ~ /ENSMUST/){nn++; if($8=="true")ng++}} END{printf "multi-exon truth in_graph %.3f; novel in_graph %.3f\n", g/n, ng/nn}' $P/oracle/truthcheck.tsv
    RUST_LOG=info $TX solve-loci --loci $P/oracle/loci.jsonl --out $P/oracle/solve --lambda 8 --guided-factors 0 2>&1 | grep -oE "identification layer.*" | cut -c1-200
    if [ $KIND = main ]; then
      (cd python && uv run python gate1b_report.py --exp ../$P --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz > ../$P/eval/report.log 2>&1) || echo "eval failed"
    else
      (cd python && uv run python gate1b_report.py --exp ../$P --truth ../$GT/truth_expressed.gtf --counts ../$GT/hs_GENCODE38.basic_annotation.counts.tsv.gz --truth-subset ../$E/truth_remaining.txt --baselines stringtie3=baselines/stringtie3/stringtie3.gtf bambu=baselines/bambu/bambu.expressed.gtf > ../$P/eval/report.log 2>&1) || echo "eval failed"
      PREDS="stringtie3=../$E/baselines/stringtie3/stringtie3.gtf bambu=../$E/baselines/bambu/bambu.expressed.gtf"
      for g in $P/oracle/solve.lambda8.*.gtf; do PREDS="$PREDS oracle-$(basename $g .gtf | sed s/solve.//)=../$g"; done
      (cd python && uv run python control_report.py --targets-gtf ../$GT/truth_expressed.gtf --target-ids ../$E/targets.txt --pred $PREDS --regions ../$P/eval/panel_heldout.tsv --out ../$P/eval/depleted_rates.tsv 2>&1 | grep -v Warning)
    fi
    (cd python && uv run python - <<PY 2>&1 | grep -v Warning
import pandas as pd
pd.set_option("display.width",250)
s=pd.read_csv("../$P/eval/summary.tsv",sep="\t")
d=s[(s.split=="heldout")&(s.metric=="intron_chain")][["method","n_pred","precision","recall","f1","prec_known","recall_known","n_novel_calls","prec_novel","recall_novel"]].sort_values("f1",ascending=False)
print("== $DS $KIND builder_$TAG heldout"); print(d[d.method.str.contains("g0|bambu|stringtie")].round(3).to_string(index=False))
PY
    )
  done
done
echo "all done $(date -Is)"
