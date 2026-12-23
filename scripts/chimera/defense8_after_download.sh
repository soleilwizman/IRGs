#!/bin/bash
# wait for the A20 download, then submit the call job (login node, nohup)
for i in $(seq 1 240); do grep -q DOWNLOAD_DONE $HOME/irg-evo2/logs/d8-download.log && break; sleep 60; done
cd $HOME/irg-evo2 && sbatch scripts/chimera/defense8_call.sbatch
