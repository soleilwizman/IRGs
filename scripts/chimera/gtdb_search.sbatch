#!/bin/bash
# Search GTDB r232 bacterial representative proteins with IIGP, MMR_HSR1, Era, Der, EngB HMMs.
# Streams the archive once; chunks live on node-local /tmp and are deleted; only hits are kept.
# Runs after the download job (afterok) and only if its MD5 check passed.
#SBATCH --job-name=irg-gtdb-search
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
#SBATCH --time=10:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
conda activate /scratch/goodarzilab/soleilwizman-arc/envs/irg
D=/scratch/goodarzilab/soleilwizman-arc/gtdb_r232
OUT=/scratch/goodarzilab/soleilwizman-arc/irg/gtdb_search_r232
DLLOG=$(ls -t $HOME/irg-evo2/logs/irg-gtdb-dl-*.log | head -1)
grep -q GTDB_DL_OK "$DLLOG" || { echo "download MD5 not confirmed in $DLLOG; stopping"; exit 2; }
LOCAL=""
for d in "${TMPDIR:-/tmp}" /tmp; do
  if [ -d "$d" ] && [ -w "$d" ] && [ "$(df -Pk "$d" | awk 'NR==2{print $4}')" -gt $((300 * 1048576)) ]; then
    LOCAL=$d/irg-gtdb-${SLURM_JOB_ID}; break
  fi
done
[ -n "$LOCAL" ] || { echo "no node-local disk with 300 GB free"; exit 2; }
mkdir -p "$LOCAL" "$OUT"
trap 'rm -rf "$LOCAL"' EXIT
echo "== $(date) job $SLURM_JOB_ID on $(hostname)"; df -h "$LOCAL" | tail -1
gzip -dc $D/gtdb_proteins_aa_reps_r232.tar.gz | python -I $HOME/irg-evo2/scripts/gtdb_search.py \
  --hmm $HOME/irg-evo2/data/hmm/irg_search_5.hmm --out "$OUT" --tmp "$LOCAL" \
  --chunk-genomes 1500 --workers 15 --cpu-per-worker 2
rc=$?
echo "GTDB_SEARCH_EXIT $rc $(date)"; ls -la "$OUT"
exit $rc
