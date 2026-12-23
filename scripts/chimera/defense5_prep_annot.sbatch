#!/bin/bash
# A18 H steps 1+3: pyrodigal calls, DefenseFinder and PADLOC on the 28 held-out genomes (same versions/models as A14). CPU only.
#SBATCH --job-name=irg-d5-annot
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=48
#SBATCH --mem=160G
#SBATCH --time=04:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; D=$S/irg/defense_db; O=$S/irg/defense5; mkdir -p $O/df $O/padloc
export TMPDIR=$S/tmp/d5annot_$SLURM_JOB_ID; mkdir -p $TMPDIR; trap 'rm -rf "$TMPDIR"' EXIT
export PATH=$S/envs/irg-df/bin:$PATH
echo "== $(date) prep"
python -I $W/scripts/defense2_prep.py --genes $W/data/defense5/heldout_genes.tsv --genomes $S/irg/ncbi_full --out $O || exit 2
n=$(ls $O/prot/*.faa | wc -l); echo "genomes: $n; loci: $(($(wc -l < $O/irg_loci.tsv) - 1))"
{ echo "defense-finder $(defense-finder version 2>&1 | tail -1)"; ls $D/df_models; } > $O/versions.txt
ls $O/prot/*.faa | xargs -P 48 -I{} sh -c 'a=$(basename {} .faa); [ -s '"$O"'/df/$a/done ] || { defense-finder run --skip-model-version-check --db-type gembase --models-dir '"$D"'/df_models -w 1 -o '"$O"'/df/$a {} > '"$O"'/df/$a.log 2>&1 && echo ok > '"$O"'/df/$a/done; }'
echo "df done: $(ls $O/df/*/done 2>/dev/null | wc -l) / $n"
export PATH=$S/envs/irg-padloc/bin:$PATH
padloc --version >> $O/versions.txt 2>&1
ls $O/prot/*.faa | xargs -P 48 -I{} sh -c 'a=$(basename {} .faa); [ -s '"$O"'/padloc/$a/done ] || { mkdir -p '"$O"'/padloc/$a && padloc --faa {} --gff '"$O"'/prot/$a.gff --outdir '"$O"'/padloc/$a --cpu 1 > '"$O"'/padloc/$a.log 2>&1 && echo ok > '"$O"'/padloc/$a/done; }'
echo "padloc done: $(ls $O/padloc/*/done 2>/dev/null | wc -l) / $n"; echo "== $(date) ANNOT_DONE"
