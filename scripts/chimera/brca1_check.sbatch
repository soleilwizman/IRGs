#!/bin/bash
# IRG project install check: Evo 2 BRCA1 notebook, (1) evo2_1b_base in the evo2-te env (FP8 via
# Transformer Engine; the notebook's own model, expected AUROC 0.73), then (2) evo2_7b in the
# bcr-evo2 env (bf16, used read-only; the model the IRG pipeline will use).
# Checkpoints go to node-local /tmp and are deleted at exit. Does not touch ~/evo3.
#SBATCH --job-name=irg-brca1
#SBATCH --partition=gpu,goodarzilab_gpu_priority
#SBATCH --nodes=1
#SBATCH --gpus-per-node=1
#SBATCH --cpus-per-gpu=8
#SBATCH --mem=64G
#SBATCH --time=02:30:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
W=$HOME/irg-evo2
ENVS=/scratch/goodarzilab/soleilwizman-arc/envs
LOCAL=""
for d in "${TMPDIR:-/tmp}" /tmp; do
  if [ -d "$d" ] && [ -w "$d" ] && [ "$(df -Pk "$d" | awk 'NR==2{print $4}')" -gt $((60 * 1048576)) ]; then
    LOCAL=$d/irg-${SLURM_JOB_ID}; break
  fi
done
[ -n "$LOCAL" ] || { echo "no node-local disk with 60 GB free"; exit 2; }
mkdir -p "$LOCAL/hf" "$LOCAL/tmp" "$W/results/brca1"
trap 'rm -rf "$LOCAL"' EXIT
export HF_HOME=$LOCAL/hf TMPDIR=$LOCAL/tmp HF_HUB_DISABLE_PROGRESS_BARS=1 PYTHONNOUSERSITE=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
echo "== $(date) job $SLURM_JOB_ID on $(hostname)"
nvidia-smi --query-gpu=index,name,memory.total --format=csv,noheader
conda activate "$ENVS/evo2-te"
python -I "$W/scripts/brca1_check.py" --inputs "$W/data/brca1/brca1_inputs.jsonl" \
  --model evo2_1b_base --batch 8 --out "$W/results/brca1/evo2_1b_base_te"
echo "BRCA1_1B_EXIT $?"
rm -rf "$LOCAL/hf/hub"
conda deactivate; conda activate "$ENVS/bcr-evo2"
python -I "$W/scripts/brca1_check.py" --inputs "$W/data/brca1/brca1_inputs.jsonl" \
  --model evo2_7b --batch 4 --out "$W/results/brca1/evo2_7b_bf16"
echo "BRCA1_7B_EXIT $? $(date)"
