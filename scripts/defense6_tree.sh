#!/bin/bash
# A18 P: trim, ML tree, constrained tree, AU test, FastTree sensitivity. Run from repo root in the irg env.
set -euo pipefail
A=data/defense6; R=results/defense6/iq; T=${THREADS:-8}; mkdir -p $R
trimal -in $A/gdom.linsi.afa -out $A/gdom.trim.afa -gappyout
iqtree3 -s $A/gdom.trim.afa -m MFP -mset LG,WAG,JTT -mrate G,R -mfreq FU,F -B 1000 -alrt 1000 -T $T -seed 20261223 -pre $R/main -redo -quiet
M=$(grep "Best-fit model according to BIC" $R/main.iqtree | awk '{print $NF}'); echo "best model $M"
python -I scripts/defense6_tree_analyze.py constraint > $R/constraint.tre
iqtree3 -s $A/gdom.trim.afa -m "$M" -g $R/constraint.tre -T $T -seed 20261223 -pre $R/constr -redo -quiet
cat $R/main.treefile $R/constr.treefile > $R/user_trees.nwk
iqtree3 -s $A/gdom.trim.afa -m "$M" -z $R/user_trees.nwk -te $R/main.treefile -n 0 -zb 10000 -au -T $T -seed 20261223 -pre $R/au -redo -quiet
FastTree -lg -gamma -quiet $A/gdom.linsi.afa > $R/fasttree_untrimmed.tre
echo done
