#!/bin/bash
# A14 Stage 1 step 2: stream the GTDB r232 reps protein archive once; keep the 4,125 non-IRG reps of the 105 IRG genera.
#SBATCH --job-name=irg-d2-extract
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; O=$S/irg/defense2/genus_faa
conda activate $S/envs/irg
echo "== $(date) extract"
gzip -dc $S/gtdb_r232/gtdb_proteins_aa_reps_r232.tar.gz | python -I $W/scripts/defense2_extract.py --reps $W/data/defense2/genus_reps.tsv --out $O
echo "== $(date) done"
