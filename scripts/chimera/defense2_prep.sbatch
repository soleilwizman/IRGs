#!/bin/bash
# A14 Stage 1 step 1: whole-genome pyrodigal calls for the 217 IRG genomes. CPU only.
#SBATCH --job-name=irg-d2-prep
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; O=$S/irg/defense2; mkdir -p $O
conda activate $S/envs/irg-df
echo "== $(date) prep"
python -I $W/scripts/defense2_prep.py --genes $W/data/windows_full/genes.tsv --genomes $S/irg/ncbi_full --out $O || exit 2
echo "genomes: $(ls $O/prot/*.faa | wc -l)"; echo "== $(date) PREP_DONE"
