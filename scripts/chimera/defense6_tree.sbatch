#!/bin/bash
# A18 P (with A18a): ModelFinder, then the ML tree (UFBoot 1000, SH-aLRT 1000) and the constrained tree in parallel, then the AU test.
# IQ-TREE 3.1.4. The trimmed alignment and constraint tree are made locally (trimAl 1.5, scripts/defense6_tree_analyze.py constraint). CPU only.
#SBATCH --job-name=irg-tree
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; I=$S/tools/iqtree-3.1.4-Linux-intel/bin/iqtree3
A=$W/data/defense6/gdom.trim.afa; O=$W/results/defense6/iq; mkdir -p $O
echo "== $(date) ModelFinder"
$I -s $A -m MF -mset LG,WAG,JTT -mrate G,R -mfreq FU,F -T 16 -seed 20261223 -pre $O/mf -redo -quiet || exit 2
M=$(grep "Best-fit model according to BIC" $O/mf.iqtree | awk '{print $NF}'); echo "best model $M"
echo "== $(date) main + constrained"
$I -s $A -m $M -B 1000 -alrt 1000 -T 8 -seed 20261223 -pre $O/main -redo -quiet &
$I -s $A -m $M -g $O/constraint.tre -T 8 -seed 20261223 -pre $O/constr -redo -quiet &
wait
cat $O/main.treefile $O/constr.treefile > $O/user_trees.nwk  # not au.trees: IQ-TREE writes PREFIX.trees itself
echo "== $(date) AU"
$I -s $A -m $M -z $O/user_trees.nwk -te $O/main.treefile -n 0 -zb 10000 -au -T 16 -seed 20261223 -pre $O/au -redo -quiet
echo "== $(date) TREE_DONE"
