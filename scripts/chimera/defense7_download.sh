#!/bin/bash
# A19 R1/R2b: download the 9,341 genomes (NCBI genomic FASTA) to scratch. Runs on the login node with nohup (needs internet).
set -uo pipefail
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; O=$S/irg/defense7/ncbi; DS=$S/tools/ncbi/datasets
mkdir -p $O && cd $O
echo "== $(date) dehydrated download"
[ -s d7.zip ] || $DS download genome accession --inputfile $W/data/defense7/accessions.txt --include genome --dehydrated --filename d7.zip --no-progressbar || exit 2
[ -d pkg ] || unzip -q -o d7.zip -d pkg || exit 2
echo "== $(date) rehydrate"
for i in 1 2 3; do $DS rehydrate --directory pkg --max-workers 12 --no-progressbar && break; echo "retry $i"; sleep 60; done
n=$(find pkg/ncbi_dataset/data -name '*_genomic.fna' | wc -l); echo "fasta files: $n"
echo "== $(date) DOWNLOAD_DONE"
