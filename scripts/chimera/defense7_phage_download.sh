#!/bin/bash
# A19 R2b: NCBI Virus complete Caudoviricetes genomes (taxid 2731619), downloaded on the run date. Login node, nohup.
set -uo pipefail
S=/scratch/goodarzilab/soleilwizman-arc; O=$S/irg/defense7/phage; DS=$S/tools/ncbi/datasets
mkdir -p $O && cd $O
echo "== $(date) download"
for i in 1 2 3; do $DS download virus genome taxon 2731619 --complete-only --include genome --filename cau.zip --no-progressbar && break; echo "retry $i"; sleep 120; done
unzip -q -o cau.zip -d pkg && ls -la pkg/ncbi_dataset/data
echo "seqs: $(grep -c '>' pkg/ncbi_dataset/data/genomic.fna)"
echo "== $(date) PHAGE_DONE"
