#!/bin/bash
# Experiment 2a: (re)run DefenseFinder on windows without a done marker, offline (no GitHub version check;
# models installed 2026-12-22 04:38 PT by build_defense_envs.sbatch). CPU only.
#SBATCH --job-name=irg-exp2a-df
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=01:30:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
source /opt/conda/etc/profile.d/conda.sh
S=/scratch/goodarzilab/soleilwizman-arc; D=$S/irg/defense_db; O=$S/irg/exp2a
export TMPDIR=$S/tmp/exp2a_df_$SLURM_JOB_ID; mkdir -p $TMPDIR; trap 'rm -rf "$TMPDIR"' EXIT
conda activate $S/envs/irg-df
cat $D/df_models/*/metadata.yml 2>/dev/null | grep -iE "^(name|vers)" > $O/df_models_version.txt
echo "== $(date) defense-finder (offline)"
ls $O/win/*.faa | xargs -P 32 -I{} sh -c 'l=$(basename {} .faa); [ -s '"$O"'/df/$l/done ] || { rm -rf '"$O"'/df/$l; defense-finder run --skip-model-version-check --models-dir '"$D"'/df_models -w 1 -o '"$O"'/df/$l {} > '"$O"'/df/$l.log 2>&1 && echo ok > '"$O"'/df/$l/done; }'
echo "df done: $(ls $O/df/*/done 2>/dev/null | wc -l) / $(ls $O/win/*.faa | wc -l)"
echo "== $(date) done"
