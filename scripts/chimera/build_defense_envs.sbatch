#!/bin/bash
# Experiment 2a tools on scratch (CPU): DefenseFinder (+ models), PADLOC (+ database), geNomad (+ database),
# and pyrodigal for gene calls. Separate envs to avoid dependency clashes. Does not touch ~/evo3.
#SBATCH --job-name=irg-defenv
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
S=/scratch/goodarzilab/soleilwizman-arc
export CONDA_PKGS_DIRS=$S/tmp/conda_pkgs PIP_CACHE_DIR=$S/tmp/pip_cache
D=$S/irg/defense_db; mkdir -p $D
echo "== $(date) defense-finder"
conda create -y -q -p $S/envs/irg-df -c conda-forge -c bioconda python=3.11 hmmer pyrodigal biopython pandas && \
conda activate $S/envs/irg-df && pip install -q mdmparis-defense-finder && \
defense-finder update --models-dir $D/df_models && defense-finder version; echo "DF_RC $?"
pip list 2>/dev/null | grep -iE "defense|macsy|pyrodigal"; conda deactivate
echo "== $(date) padloc"
conda create -y -q -p $S/envs/irg-padloc -c conda-forge -c bioconda -c padlocbio padloc && \
conda activate $S/envs/irg-padloc && padloc --db-update && padloc --version; echo "PADLOC_RC $?"
conda deactivate
echo "== $(date) genomad"
conda create -y -q -p $S/envs/irg-genomad -c conda-forge -c bioconda genomad && \
conda activate $S/envs/irg-genomad && genomad download-database $D && genomad --version; echo "GENOMAD_RC $?"
ls -la $D
echo "== $(date) done"
