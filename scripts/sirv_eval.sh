#!/bin/bash
# Evaluate every method on the SIRV spike-ins under each annotation regime.
set -euo pipefail
source /scratch1/txp-discovery-recomb2027/env/env.sh
ROOT=/scratch1/txp-discovery-recomb2027; cd $ROOT/python
S=../data/sirv; SIRV=$S/SIRV_Set4_Norm_Sequences_20210507
TRUTH=$SIRV/SIRV_isoforms_multi-fasta-annotation_C_20210507.gtf
for DS in ${DATASETS:-pacbio ont}; do
  for REGIME in complete insufficient overannotated; do
    D=$S/run/$DS/$REGIME
    [ -s $D/oracle/solve.lambda256.g0-rep.gtf ] || { echo "skip $DS $REGIME"; continue; }
    PREDS="ours-id=$D/oracle/solve.lambda256.g0-id.gtf ours-rep=$D/oracle/solve.lambda256.g0-rep.gtf"
    [ -s $D/baselines/stringtie3.gtf ] && PREDS="$PREDS stringtie3=$D/baselines/stringtie3.gtf"
    [ -s $D/baselines/isoquant/OUT/OUT.transcript_models.gtf ] && PREDS="$PREDS isoquant=$D/baselines/isoquant/OUT/OUT.transcript_models.gtf"
    [ -s $D/baselines/bambu/bambu.expressed.gtf ] && PREDS="$PREDS bambu=$D/baselines/bambu/bambu.expressed.gtf"
    echo "=== $DS / $REGIME"
    uv run python eval_gtf.py --truth $TRUTH --annotation $S/ann/$REGIME.gtf --pred $PREDS --out $D/eval.tsv 2>&1 | grep -v Warning | grep -E "method|intron_chain" | cut -c1-190
    if [ $REGIME = insufficient ]; then
      uv run python control_report.py --targets-gtf $TRUTH --target-ids $S/ann/withheld_ids.txt --pred $PREDS \
        --regions <(printf "locus\tchrom\tstrand\tstart\tend\n"; for c in SIRV1 SIRV2 SIRV3 SIRV4 SIRV5 SIRV6 SIRV7; do printf "%s\t%s\t+\t0\t200000\n%s\t%s\t-\t0\t200000\n" $c $c $c $c; done) \
        --out $D/withheld_recovery.tsv 2>&1 | grep -v Warning | cut -c1-140
    fi
    if [ $REGIME = overannotated ]; then
      uv run python control_report.py --targets-gtf $S/ann/overannotated.gtf --target-ids <(cut -f1 $S/ann/decoy_ids.tsv | tail -n +2) --pred $PREDS \
        --regions <(printf "locus\tchrom\tstrand\tstart\tend\n"; for c in SIRV1 SIRV2 SIRV3 SIRV4 SIRV5 SIRV6 SIRV7; do printf "%s\t%s\t+\t0\t200000\n%s\t%s\t-\t0\t200000\n" $c $c $c $c; done) \
        --out $D/decoy_rate.tsv 2>&1 | grep -v Warning | cut -c1-140
    fi
  done
done
