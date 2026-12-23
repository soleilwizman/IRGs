#!/bin/bash
# A20: after the call job, choose working sets and submit defense calls + pangenome clustering (login node, nohup)
W=$HOME/irg-evo2; S=/scratch/goodarzilab/soleilwizman-arc
for i in $(seq 1 720); do f=$(ls -t $W/logs/irg-d8-call-*.log 2>/dev/null | head -1); [ -n "$f" ] && grep -q CALL_DONE $f && break; sleep 60; done
cd $W && $S/envs/irg/bin/python -I scripts/defense8_choose.py $S/irg/defense8 || exit 2
sbatch scripts/chimera/defense8_annot.sbatch; sbatch scripts/chimera/defense8_pan.sbatch; echo "== CHAIN_DONE"
