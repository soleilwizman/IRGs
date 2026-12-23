#!/bin/bash
# A14 Stage 1 step 4: per IRG genus, MMseqs2 easy-cluster (30% id, 80% cov, cov-mode 0) of all species reps' proteins,
# with IRG genomes represented by their pyrodigal proteins. Keeps cluster tables only. CPU only.
#SBATCH --job-name=irg-d2-cluster
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=48
#SBATCH --mem=180G
#SBATCH --time=24:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; O=$S/irg/defense2; mkdir -p $O/clu
export TMPDIR=$S/tmp/d2clu_$SLURM_JOB_ID; mkdir -p $TMPDIR; trap 'rm -rf "$TMPDIR"' EXIT
conda activate $S/envs/irg-genomad
mmseqs version > $O/mmseqs_version.txt
grep -q EXTRACT_DONE $(ls -t $HOME/irg-evo2/logs/irg-d2-extract-*.log | head -1) || { echo "extract not done"; exit 2; }
for g in $(cut -f2 $W/data/defense2/irg_genome_genus.tsv | tail -n +2 | sort -u); do
  [ -s $O/clu/${g}_cluster.tsv.gz ] && continue
  in=$TMPDIR/$g.faa; : > $in
  [ -s $O/genus_faa/$g.faa ] && cat $O/genus_faa/$g.faa >> $in
  for a in $(awk -v g=$g '$2==g{print $1}' $W/data/defense2/irg_genome_genus.tsv); do
    sed "s/^>\([^ ]*\).*/>$a|\1/" $O/prot/$a.faa >> $in
  done
  echo "$(date +%T) $g $(grep -c '>' $in) proteins"
  mmseqs easy-cluster $in $TMPDIR/$g $TMPDIR/tmp_$g --min-seq-id 0.3 -c 0.8 --cov-mode 0 --threads 48 --split-memory-limit 150G -v 1 > $TMPDIR/$g.log 2>&1 \
    && gzip -c $TMPDIR/${g}_cluster.tsv > $O/clu/${g}_cluster.tsv.gz || { echo "FAILED $g"; tail -5 $TMPDIR/$g.log; }
  rm -rf $in $TMPDIR/${g}_* $TMPDIR/tmp_$g
done
echo "genera clustered: $(ls $O/clu/*_cluster.tsv.gz | wc -l)"; echo "== $(date) CLUSTER_DONE"
