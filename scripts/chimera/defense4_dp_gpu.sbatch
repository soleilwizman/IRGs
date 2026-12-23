#!/bin/bash
# A17 DefensePredictor GPU step: ESM2-150M embeddings only (package function). Hard limit 2 h = at most 2 GPU-h.
#SBATCH --job-name=irg-dp-gpu
#SBATCH --partition=gpu,goodarzilab_gpu_priority
#SBATCH --nodes=1
#SBATCH --gpus-per-node=1
#SBATCH --cpus-per-gpu=8
#SBATCH --mem=96G
#SBATCH --time=2:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; O=$S/irg/defense4
conda activate $S/envs/irg-dp
export TMPDIR=$S/tmp
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
python -I $W/scripts/defense4_dp.py embed --o $O
echo "== $(date) DP_embed_END"
