#!/bin/bash
# A14 Stage 1 step 3: DefenseFinder (contig-aware, gembase ids) + PADLOC on each whole IRG genome. CPU only.
#SBATCH --job-name=irg-d2-annot
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=48
#SBATCH --mem=160G
#SBATCH --time=08:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
S=/scratch/goodarzilab/soleilwizman-arc; D=$S/irg/defense_db; O=$S/irg/defense2; mkdir -p $O/df $O/padloc
export TMPDIR=$S/tmp/d2annot_$SLURM_JOB_ID; mkdir -p $TMPDIR; trap 'rm -rf "$TMPDIR"' EXIT
conda activate $S/envs/irg-df
{ echo "defense-finder $(defense-finder version 2>&1 | tail -1)"; ls $D/df_models; } > $O/versions.txt
n=$(ls $O/prot/*.faa | wc -l)
echo "== $(date) defense-finder on $n genomes"
ls $O/prot/*.faa | xargs -P 48 -I{} sh -c 'a=$(basename {} .faa); [ -s '"$O"'/df/$a/done ] || { defense-finder run --skip-model-version-check --db-type gembase --models-dir '"$D"'/df_models -w 1 -o '"$O"'/df/$a {} > '"$O"'/df/$a.log 2>&1 && echo ok > '"$O"'/df/$a/done; }'
echo "df done: $(ls $O/df/*/done 2>/dev/null | wc -l) / $n"
conda deactivate; conda activate $S/envs/irg-padloc
padloc --version >> $O/versions.txt 2>&1
echo "== $(date) padloc"
ls $O/prot/*.faa | xargs -P 48 -I{} sh -c 'a=$(basename {} .faa); [ -s '"$O"'/padloc/$a/done ] || { mkdir -p '"$O"'/padloc/$a && padloc --faa {} --gff '"$O"'/prot/$a.gff --outdir '"$O"'/padloc/$a --cpu 1 > '"$O"'/padloc/$a.log 2>&1 && echo ok > '"$O"'/padloc/$a/done; }'
echo "padloc done: $(ls $O/padloc/*/done 2>/dev/null | wc -l) / $n"; echo "== $(date) ANNOT_DONE"
