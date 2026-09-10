#!/bin/bash
# Confirmatory runs under the C1 defaults: Gate -1C (locus rebuild) and the decoy control
# (locus rebuild with the decoy annotation, reusing the existing StringTie3/Bambu outputs).
cd /scratch1/txp-discovery-recomb2027
source env/env.sh
bash scripts/gate_minus1C_c1.sh C1 > experiments/gate_minus1C/layer_C1.log 2>&1
for DS in ont pacbio; do
  D=experiments/controls/decoy/${DS}_c1
  rm -rf $D && mkdir -p $D/eval
  ln -s ../$DS/baselines $D/baselines
  ln -s ../../../gate_minus1B/$DS/truth_support.tsv $D/truth_support.tsv
  SUBDIR=${DS}_c1 DATASETS=$DS bash scripts/control_decoy.sh >> experiments/controls/decoy_C1.log 2>&1
done
echo "queue C1 confirm done $(date -Is)" >> experiments/gate_minus1C/layer_C1.log
