#!/bin/bash
# IRG Experiment 3: insertion swap (insertions and deletions, total log-likelihood), evo2_7b bf16
# (bcr-evo2 env, used read-only). score_exp3.py stops itself (exit 4) if the projected
# GPU-hours exceed BUDGET. Checkpoint on node-local /tmp, deleted at exit. Does not touch ~/evo3.
# Parameters via --export: TAG BUDGET (GPU-h) [BATCH] [VARFILE]
#SBATCH --job-name=irg-exp3
#SBATCH --partition=gpu,goodarzilab_gpu_priority
#SBATCH --nodes=1
#SBATCH --gpus-per-node=1
#SBATCH --cpus-per-gpu=8
#SBATCH --mem=64G
#SBATCH --time=4:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
W=$HOME/irg-evo2
LOCAL=""
for d in "${TMPDIR:-/tmp}" /tmp; do
  if [ -d "$d" ] && [ -w "$d" ] && [ "$(df -Pk "$d" | awk 'NR==2{print $4}')" -gt $((60 * 1048576)) ]; then
    LOCAL=$d/irg-${SLURM_JOB_ID}; break
  fi
done
[ -n "$LOCAL" ] || { echo "no node-local disk with 60 GB free"; exit 2; }
mkdir -p "$LOCAL/hf" "$LOCAL/tmp"
trap 'rm -rf "$LOCAL"' EXIT
export HF_HOME=$LOCAL/hf TMPDIR=$LOCAL/tmp HF_HUB_DISABLE_PROGRESS_BARS=1 PYTHONNOUSERSITE=1 TQDM_DISABLE=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
conda activate /scratch/goodarzilab/soleilwizman-arc/envs/bcr-evo2
echo "== $(date) job $SLURM_JOB_ID on $(hostname): exp3 $TAG budget $BUDGET GPU-h"
nvidia-smi --query-gpu=index,name,memory.total --format=csv,noheader
python -I "$W/scripts/score_exp3.py" --panel "$W/data/panel_exp3" ${VARFILE:+--variants "$W/data/panel_exp3/$VARFILE"} \
  --out "$W/results/exp3/$TAG" --model evo2_7b --batch "${BATCH:-8}" --budget-gpu-h "$BUDGET"
rc=$?
echo "PILOT_EXIT $rc $(date)"
exit $rc
