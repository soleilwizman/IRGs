#!/bin/bash
# A18 H step 2: stream the GTDB r232 reps protein archive once; keep the non-IRG reps of the 24 held-out genera
# (held-out and Stage 1 genomes are flagged is_irg_genome=1 and so left out).
#SBATCH --job-name=irg-d5-extract
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; O=$S/irg/defense5/genus_faa
gzip -dc $S/gtdb_r232/gtdb_proteins_aa_reps_r232.tar.gz | $S/envs/irg/bin/python -I $W/scripts/defense2_extract.py --reps $W/data/defense5/genus_reps.tsv --out $O
echo "== $(date) done"
