#!/bin/bash
# A18 S: ESMFold on 322 proteins. Hard limit 40 min (pre-registered).
#SBATCH --job-name=irg-esmfold
#SBATCH --partition=gpu,goodarzilab_gpu_priority
#SBATCH --nodes=1
#SBATCH --gpus-per-node=1
#SBATCH --cpus-per-gpu=8
#SBATCH --mem=64G
#SBATCH --time=0:40:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; O=$S/irg/defense6
export TMPDIR=$S/tmp HF_HOME=$S/hf HF_HUB_OFFLINE=1
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
$S/envs/irg-fold-venv/bin/python -I $W/scripts/defense6_esmfold.py $W/data/defense6/fold_in.faa $O
echo "== $(date) ESMFOLD_END"
