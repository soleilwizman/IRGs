#!/bin/bash
# A19 R1 step 3: DefenseFinder and PADLOC on the chosen IRG-carrying genomes (same versions/models as A14). CPU only.
# Run only after defense7_choose.py has written the power figure.
#SBATCH --job-name=irg-d7-annot
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=48
#SBATCH --mem=180G
#SBATCH --time=08:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; D=$S/irg/defense_db; O=$S/irg/defense7; mkdir -p $O/df $O/padloc
[ -s $W/data/defense7/power.json ] || { echo "power figure not written"; exit 2; }
export TMPDIR=$S/tmp/d7annot_$SLURM_JOB_ID; mkdir -p $TMPDIR; trap 'rm -rf "$TMPDIR"' EXIT
L=$TMPDIR/list; cut -f1 $W/data/defense7/irg_genome_genus.tsv | tail -n +2 > $L; n=$(wc -l < $L); echo "genomes: $n"
export PATH=$S/envs/irg-df/bin:$PATH
{ echo "defense-finder $(defense-finder version 2>&1 | tail -1)"; ls $D/df_models; } > $O/versions.txt
cat $L | xargs -P 48 -I{} sh -c 'a={}; [ -s '"$O"'/df/$a/done ] || { defense-finder run --skip-model-version-check --db-type gembase --models-dir '"$D"'/df_models -w 1 -o '"$O"'/df/$a '"$O"'/prot/$a.faa > '"$O"'/df/$a.log 2>&1 && echo ok > '"$O"'/df/$a/done; }'
echo "df done: $(ls $O/df/*/done 2>/dev/null | wc -l) / $n"
export PATH=$S/envs/irg-padloc/bin:$PATH
padloc --version >> $O/versions.txt 2>&1
cat $L | xargs -P 48 -I{} sh -c 'a={}; [ -s '"$O"'/padloc/$a/done ] || { mkdir -p '"$O"'/padloc/$a && padloc --faa '"$O"'/prot/$a.faa --gff '"$O"'/prot/$a.gff --outdir '"$O"'/padloc/$a --cpu 1 > '"$O"'/padloc/$a.log 2>&1 && echo ok > '"$O"'/padloc/$a/done; }'
echo "padloc done: $(ls $O/padloc/*/done 2>/dev/null | wc -l) / $n"; echo "== $(date) ANNOT_DONE"
