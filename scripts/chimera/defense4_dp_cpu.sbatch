#!/bin/bash
# A17 DefensePredictor CPU steps (prep or predict). Pass STEP via --export.
#SBATCH --job-name=irg-dp-cpu
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=48
#SBATCH --mem=180G
#SBATCH --time=12:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; O=$S/irg/defense4
conda activate $S/envs/irg-dp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 TMPDIR=$S/tmp
python -I $W/scripts/defense4_dp.py $STEP --o $O --genomes $S/irg/ncbi_full --d $S/irg/defense2 --jobs 46
echo "== $(date) DP_${STEP}_END"
