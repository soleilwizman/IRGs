#!/bin/bash
# A20 step 4: per species, MMseqs2 easy-cluster (80% identity, 80% coverage, cov-mode 0) of the working-set proteins. CPU only.
#SBATCH --job-name=irg-d8-pan
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=48
#SBATCH --mem=180G
#SBATCH --time=08:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; O=$S/irg/defense8; mkdir -p $O/pan
export TMPDIR=$S/tmp/d8pan_$SLURM_JOB_ID; mkdir -p $TMPDIR; trap 'rm -rf "$TMPDIR"' EXIT
export PATH=$S/envs/irg-genomad/bin:$PATH
mmseqs version > $O/mmseqs_version.txt
tail -n +2 $W/data/defense8/working.tsv | cut -f2 | sort -u | while read sp; do
  t=$(echo "$sp" | sed 's/^s__//; s/[^A-Za-z0-9]/_/g'); [ -s $O/pan/${t}_cluster.tsv.gz ] && continue
  in=$TMPDIR/$t.faa; : > $in
  for a in $(awk -F'\t' -v s="$sp" '$2==s{print $1}' $W/data/defense8/working.tsv); do sed "s/^>\([^ ]*\).*/>$a|\1/" $O/prot/$a.faa >> $in; done
  echo "$(date +%T) $sp $(grep -c '>' $in) proteins"
  mmseqs easy-cluster $in $TMPDIR/$t $TMPDIR/tmp_$t --min-seq-id 0.8 -c 0.8 --cov-mode 0 --threads 48 --split-memory-limit 150G -v 1 > $TMPDIR/$t.log 2>&1 \
    && gzip -c $TMPDIR/${t}_cluster.tsv > $O/pan/${t}_cluster.tsv.gz || { echo "FAILED $sp"; tail -5 $TMPDIR/$t.log; }
  rm -rf $in $TMPDIR/${t}_* $TMPDIR/tmp_$t
done
echo "species clustered: $(ls $O/pan/*_cluster.tsv.gz | wc -l)"; echo "== $(date) PAN_DONE"
