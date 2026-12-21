#!/bin/bash
# Small CPU env for the IRG project on Chimera: HMMER, MAFFT, Biopython, pandas.
#SBATCH --job-name=irg-env
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
E=/scratch/goodarzilab/soleilwizman-arc/envs/irg
export CONDA_PKGS_DIRS=/scratch/goodarzilab/soleilwizman-arc/tmp/conda_pkgs
conda create -y -q -p $E -c conda-forge -c bioconda python=3.11 hmmer mafft biopython pandas numpy && \
conda activate $E && hmmsearch -h | head -2 && mafft --version && touch $E/.irg_env_ok && echo IRG_ENV_OK
