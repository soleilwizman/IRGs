#!/bin/bash
# Download GTDB r232 representative-genome proteins (123 GB) + metadata to lab scratch, then check MD5.
# Approved by the user 2026-12-21 ("use scratch"). Resumable (wget -c): resubmit to continue. 16 h limit fits before the 22 Dec downtime.
#SBATCH --job-name=irg-gtdb-dl
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=16:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
D=/scratch/goodarzilab/soleilwizman-arc/gtdb_r232
B=https://data.gtdb.aau.ecogenomic.org/releases/release232/232.0
mkdir -p $D && cd $D
echo "== $(date) start on $(hostname)"; df -h /scratch | tail -1
for f in MD5SUM.txt VERSION.txt bac120_metadata_r232.tsv.gz bac120_taxonomy_r232.tsv.gz ar53_taxonomy_r232.tsv.gz; do
  wget -q -c --tries=20 --waitretry=30 "$B/$f" || echo "FAILED $f"
done
wget -q -c --tries=50 --waitretry=60 --read-timeout=120 "$B/genomic_files_reps/gtdb_proteins_aa_reps_r232.tar.gz"
echo "wget exit $? $(date)"; ls -la $D
grep -E "gtdb_proteins_aa_reps_r232.tar.gz|bac120_metadata_r232.tsv.gz|bac120_taxonomy_r232.tsv.gz" MD5SUM.txt | sed 's#  .*/#  #' > md5_subset.txt
cat md5_subset.txt
md5sum -c md5_subset.txt && echo "GTDB_DL_OK $(date)" || echo "GTDB_DL_MD5_FAIL $(date)"
