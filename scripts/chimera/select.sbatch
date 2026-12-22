#!/bin/bash
# Build IRG / control / housekeeping sets from the GTDB search (amendments A1, A2, A5, A6).
#SBATCH --job-name=irg-select
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=96G
#SBATCH --time=02:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
conda activate /scratch/goodarzilab/soleilwizman-arc/envs/irg
W=$HOME/irg-evo2
python -I $W/scripts/select_genes.py --search /scratch/goodarzilab/soleilwizman-arc/irg/gtdb_search_r232 \
  --hmm $W/data/hmm/irg_search_5.hmm --tax232 $W/data/gtdb/bac120_taxonomy_r232.tsv.gz \
  --tax220 $W/data/gtdb/bac120_taxonomy_r220.tsv.gz --pilot-prot $W/data/windows_pilot6/prot.fa \
  --out $W/data/full_sets
echo "SELECT_EXIT $? $(date)"
