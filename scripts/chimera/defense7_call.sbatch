#!/bin/bash
# A19 R1 step 1: pyrodigal + IIGP search on the downloaded genomes. CPU only.
#SBATCH --job-name=irg-d7-call
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=48
#SBATCH --mem=180G
#SBATCH --time=12:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; O=$S/irg/defense7
grep -q DOWNLOAD_DONE $W/logs/d7-download.log || { echo "download not done"; exit 2; }
export PATH=$S/envs/irg/bin:$PATH   # hmmsearch 3.4
$S/envs/irg-df/bin/python -I $W/scripts/defense7_call.py --genomes $W/data/defense7/genomes.tsv \
  --fna-root $O/ncbi/pkg/ncbi_dataset/data --out $O --hmm $W/data/hmm/irg_search_5.hmm --cpu 48
