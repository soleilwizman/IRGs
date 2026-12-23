#!/bin/bash
# A16 deep dive: Pfam (selected profiles) on all proteins of the 217 IRG genomes; full Pfam on IRGs and the genes within 5 of them; global MMseqs2 families (30%/80%, cov-mode 0) of all proteins. CPU only.
#SBATCH --job-name=irg-d3-annot
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=48
#SBATCH --mem=180G
#SBATCH --time=24:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; D=$S/irg/defense2; O=$S/irg/defense3; mkdir -p $O
export TMPDIR=$S/tmp/d3_$SLURM_JOB_ID; mkdir -p $TMPDIR; trap 'rm -rf "$TMPDIR"' EXIT
conda activate $S/envs/irg
[ -s $O/all.faa ] || { for f in $D/prot/*.faa; do a=$(basename $f .faa); sed "s/^>\([^ ]*\).*/>$a|\1/" $f; done > $O/all.faa; }
echo "$(date +%T) proteins: $(grep -c '>' $O/all.faa)"
python -I $W/scripts/defense3_pfam_select.py $S/irg/pfam/Pfam-A.hmm $O/pfam_sel
hmmsearch --version | head -2 > $O/versions.txt
for k in mge gtp; do
  [ -s $O/hmm_$k.domtbl ] || hmmsearch --cut_ga --cpu 48 --noali -o /dev/null --domtblout $O/hmm_$k.domtbl $O/pfam_sel/$k.hmm $O/all.faa
  echo "$(date +%T) $k hits: $(grep -vc '^#' $O/hmm_$k.domtbl)"
done
conda activate $S/envs/irg-genomad
mmseqs version >> $O/versions.txt
if [ ! -s $O/global_cluster.tsv.gz ]; then
  mmseqs easy-cluster $O/all.faa $TMPDIR/glob $TMPDIR/tmp --min-seq-id 0.3 -c 0.8 --cov-mode 0 --threads 48 --split-memory-limit 150G -v 1 > $O/global_cluster.log 2>&1 \
    && gzip -c $TMPDIR/glob_cluster.tsv > $O/global_cluster.tsv.gz || { echo "FAILED global cluster"; tail -5 $O/global_cluster.log; }
fi
echo "$(date +%T) global families: $(zcat $O/global_cluster.tsv.gz | cut -f1 | sort -u | wc -l)"
conda activate $S/envs/irg
python -I - "$O/all.faa" "$W/data/defense2/deep_small_set.txt" "$O/small.faa" <<'PY'
import sys
keep = set(l.strip() for l in open(sys.argv[2]) if l.strip()); out = open(sys.argv[3], 'w'); w = False
for l in open(sys.argv[1]):
    if l.startswith('>'): w = l[1:].split()[0] in keep
    if w: out.write(l)
PY
echo "$(date +%T) small set: $(grep -c '>' $O/small.faa)"
[ -s $O/hmm_full_small.domtbl ] || hmmsearch --cut_ga --cpu 48 --noali -o /dev/null --domtblout $O/hmm_full_small.domtbl $S/irg/pfam/Pfam-A.hmm $O/small.faa
echo "$(date +%T) full-Pfam small-set hits: $(grep -vc '^#' $O/hmm_full_small.domtbl)"
echo "== $(date) D3_ANNOT_DONE"
