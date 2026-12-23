#!/bin/bash
# A19 R1 step 4: per genus, MMseqs2 easy-cluster (30%/80%, cov-mode 0) of: the genus's non-IRG GTDB reps (genus_faa) minus reps of
# species that contribute a new genome, plus the chosen new genomes, plus the Stage 1 and held-out IRG genomes of the genus. CPU only.
#SBATCH --job-name=irg-d7-cluster
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=48
#SBATCH --mem=180G
#SBATCH --time=16:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; O=$S/irg/defense7; P2=$S/irg/defense2; P5=$S/irg/defense5; mkdir -p $O/clu
export TMPDIR=$S/tmp/d7clu_$SLURM_JOB_ID; mkdir -p $TMPDIR; trap 'rm -rf "$TMPDIR"' EXIT
export PATH=$S/envs/irg-genomad/bin:$PATH
mmseqs version > $O/mmseqs_version.txt
# genome ids (GTDB form) never taken from genus_faa: reps of contributing species, and the Stage 1 / held-out IRG genomes
X=$TMPDIR/exclude; { cat $W/data/defense7/drop_reps.txt; for f in $W/data/defense2/irg_genome_genus.tsv $W/data/defense5/irg_genome_genus.tsv; do tail -n +2 $f | cut -f1 | sed 's/^/RS_/'; tail -n +2 $f | cut -f1 | sed 's/^/GB_/'; done; } | sort -u > $X
for g in $(cut -f2 $W/data/defense7/irg_genome_genus.tsv | tail -n +2 | sort -u); do
  [ -s $O/clu/${g}_cluster.tsv.gz ] && continue
  in=$TMPDIR/$g.faa; : > $in
  src=$P5/genus_faa/$g.faa; [ -s $src ] || src=$P2/genus_faa/$g.faa
  [ -s $src ] && awk -v X=$X 'BEGIN{while((getline l < X)>0) ex[l]=1} /^>/{split(substr($0,2),a,"|"); keep=!(a[1] in ex)} keep' $src >> $in
  for a in $(awk -v g=$g '$2==g{print $1}' $W/data/defense7/irg_genome_genus.tsv); do sed "s/^>\([^ ]*\).*/>$a|\1/" $O/prot/$a.faa >> $in; done
  for a in $(awk -v g=$g '$2==g{print $1}' $W/data/defense2/irg_genome_genus.tsv); do sed "s/^>\([^ ]*\).*/>$a|\1/" $P2/prot/$a.faa >> $in; done
  for a in $(awk -v g=$g '$2==g{print $1}' $W/data/defense5/irg_genome_genus.tsv); do sed "s/^>\([^ ]*\).*/>$a|\1/" $P5/prot/$a.faa >> $in; done
  echo "$(date +%T) $g $(grep -c '>' $in) proteins, $(grep '>' $in | cut -d'|' -f1 | sort -u | wc -l) genomes (src $(basename $(dirname $src)))"
  mmseqs easy-cluster $in $TMPDIR/$g $TMPDIR/tmp_$g --min-seq-id 0.3 -c 0.8 --cov-mode 0 --threads 48 --split-memory-limit 150G -v 1 > $TMPDIR/$g.log 2>&1 \
    && gzip -c $TMPDIR/${g}_cluster.tsv > $O/clu/${g}_cluster.tsv.gz || { echo "FAILED $g"; tail -5 $TMPDIR/$g.log; }
  rm -rf $in $TMPDIR/${g}_* $TMPDIR/tmp_$g
done
echo "genera clustered: $(ls $O/clu/*_cluster.tsv.gz | wc -l)"; echo "== $(date) CLUSTER_DONE"
