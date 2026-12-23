#!/bin/bash
# A19 R2b: MinCED 0.4.2 (defaults) on the R2b genomes, spacers deduplicated per genome; BLAST+ blastn-short against complete
# Caudoviricetes from NCBI Virus. Filtering (>= 95% identity over >= 95% of spacer length) is done in defense7_r2b_analyze.py. CPU only.
#SBATCH --job-name=irg-d7-r2b
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=48
#SBATCH --mem=180G
#SBATCH --time=10:00:00
#SBATCH --output=/home/soleilwizman-arc/irg-evo2/logs/%x-%j.log
set -uo pipefail
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; O=$S/irg/defense7; R=$O/r2b; mkdir -p $R/minced $R/db
B=$S/tools/blast/ncbi-blast-2.17.0+/bin; MJ=$S/tools/minced/minced.jar; FNA=$O/ncbi/pkg/ncbi_dataset/data
grep -q PHAGE_DONE $W/logs/d7-phage.log || { echo "phage download not done"; exit 2; }
echo "== $(date) minced"
tail -n +2 $W/data/defense7/r2b_genomes.tsv | cut -f1 | xargs -P 48 -I{} sh -c 'a={}; [ -s '"$R"'/minced/$a.done ] || { f=$(ls '"$FNA"'/$a/*_genomic.fna) && java -Xmx2g -jar '"$MJ"' -spacers $f '"$R"'/minced/$a.crisprs > /dev/null 2>&1 && echo ok > '"$R"'/minced/$a.done; }'
echo "minced done: $(ls $R/minced/*.done | wc -l) / $(($(wc -l < $W/data/defense7/r2b_genomes.tsv) - 1))"
java -jar $MJ --version 2>&1 | head -1 > $R/versions.txt; $B/blastn -version | head -1 >> $R/versions.txt
# spacers, deduplicated within genome (exact sequence)
: > $R/spacers.fa
for f in $R/minced/*_spacers.fa; do a=$(basename $f _spacers.fa)
  awk -v a=$a '/^>/{next} {s=toupper($0); if(!(s in seen)){seen[s]=1; n++; print ">"a"|s"n"\n"s}}' $f >> $R/spacers.fa; done
echo "spacers: $(grep -c '>' $R/spacers.fa) in $(ls $R/minced/*_spacers.fa 2>/dev/null | wc -l) genomes with arrays"
echo "== $(date) blast db"
P=$O/phage/pkg/ncbi_dataset/data/genomic.fna
[ -s $R/db/cau.nsq ] || [ -s $R/db/cau.00.nsq ] || $B/makeblastdb -in $P -dbtype nucl -out $R/db/cau -parse_seqids > $R/db/makeblastdb.log 2>&1 || $B/makeblastdb -in $P -dbtype nucl -out $R/db/cau > $R/db/makeblastdb.log 2>&1
awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next} {l+=length($0)} END{print n"\t"l}' $P > $R/phage_len.tsv
echo "phages: $(wc -l < $R/phage_len.tsv); jumbo (>=200 kb): $(awk '$2>=200000' $R/phage_len.tsv | wc -l)"
echo "== $(date) blastn-short"
$B/blastn -task blastn-short -query $R/spacers.fa -db $R/db/cau -num_threads 48 -evalue 1 -max_target_seqs 1000 \
  -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen" > $R/hits.tsv
echo "hit rows: $(wc -l < $R/hits.tsv)"; echo "== $(date) R2B_DONE"
