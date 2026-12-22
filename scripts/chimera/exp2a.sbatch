#!/bin/bash
# Experiment 2a (A9a): windows, then DefenseFinder + PADLOC per window and geNomad on all windows. CPU only.
#SBATCH --job-name=irg-exp2a
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=03:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; D=$S/irg/defense_db
O=$S/irg/exp2a; mkdir -p $O/df $O/padloc
export TMPDIR=$S/tmp/exp2a_$SLURM_JOB_ID; mkdir -p $TMPDIR; trap 'rm -rf "$TMPDIR"' EXIT
echo "== $(date) windows"
conda activate $S/envs/irg-df
python -I $W/scripts/prep_exp2a.py --genes $W/data/windows_full/genes.tsv --sets $W/data/full_sets \
  --ctrl-ids $W/data/panel_full/ctrl_noYchF_ids.txt --genomes $S/irg/ncbi_full --out $O || exit 2
n=$(ls $O/win/*.faa | wc -l); echo "windows: $n"
{ echo "defense-finder $(defense-finder version 2>&1 | tail -1)"; pip list 2>/dev/null | grep -iE "^(mdmparis-defense-finder|macsyfinder|pyrodigal) "; ls $D/df_models; } > $O/versions.txt
echo "== $(date) defense-finder"
ls $O/win/*.faa | xargs -P 32 -I{} sh -c 'l=$(basename {} .faa); [ -s '"$O"'/df/$l/done ] || { defense-finder run --skip-model-version-check --models-dir '"$D"'/df_models -w 1 -o '"$O"'/df/$l {} > '"$O"'/df/$l.log 2>&1 && mkdir -p '"$O"'/df/$l && echo ok > '"$O"'/df/$l/done; }'
echo "df done: $(ls $O/df/*/done 2>/dev/null | wc -l) / $n"
conda deactivate; conda activate $S/envs/irg-padloc
padloc --version >> $O/versions.txt 2>&1
echo "== $(date) padloc"
ls $O/win/*.faa | xargs -P 32 -I{} sh -c 'l=$(basename {} .faa); [ -s '"$O"'/padloc/$l/done ] || { mkdir -p '"$O"'/padloc/$l && padloc --faa {} --gff '"$O"'/win/$l.gff --outdir '"$O"'/padloc/$l --cpu 1 > '"$O"'/padloc/$l.log 2>&1 && echo ok > '"$O"'/padloc/$l/done; }'
echo "padloc done: $(ls $O/padloc/*/done 2>/dev/null | wc -l) / $n"
conda deactivate; conda activate $S/envs/irg-genomad
genomad --version >> $O/versions.txt 2>&1; ls $D >> $O/versions.txt
echo "== $(date) genomad"
genomad end-to-end --cleanup --threads 32 $O/windows.fna $O/genomad $D/genomad_db > $O/genomad.log 2>&1; echo "GENOMAD_RC $?"
echo "== $(date) done"
