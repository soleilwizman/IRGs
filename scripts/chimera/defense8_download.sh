#!/bin/bash
# A20: download the hotspot-test genomes (NCBI genomic FASTA) to scratch. Runs on the login node with nohup (needs internet).
set -uo pipefail
S=/scratch/goodarzilab/soleilwizman-arc; W=$HOME/irg-evo2; O=$S/irg/defense8/ncbi; DS=$S/tools/ncbi/datasets
mkdir -p $O && cd $O
echo "== $(date) dehydrated download"
[ -s d8.zip ] || $DS download genome accession --inputfile $W/data/defense8/accessions.txt --include genome --dehydrated --filename d8.zip --no-progressbar || exit 2
[ -d pkg ] || unzip -q -o d8.zip -d pkg || exit 2
echo "== $(date) rehydrate"
for i in 1 2 3; do $DS rehydrate --directory pkg --max-workers 12 --no-progressbar && break; echo "retry $i"; sleep 60; done
n=$(find pkg/ncbi_dataset/data -name '*_genomic.fna' | wc -l); echo "fasta files: $n"
echo "== $(date) DOWNLOAD_DONE"
