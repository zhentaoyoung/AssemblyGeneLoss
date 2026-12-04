#!/bin/bash
# IN ALLOCATION: miniprot index of the 4.3-Gb aardvark hap2 (GCA_054668755.1) exceeds 32 GB, so split the genome
# (or any genome given as $1, output name $2) into two contig halves, align each, and concatenate the GFFs (copies are counted per locus, so this is equivalent).
set -euo pipefail
W=$SCRATCH/AssemblyGeneLoss/copies; cd $W; a=${1:-GCA_054668755.1}; o=${2:-$a}; rm -f out/$o.gff
zcat genomes/$a.fna.gz | awk -v p=split_$a 'BEGIN{n=0} /^>/{n++} {f=(n%2? p".1.fa": p".2.fa"); print > f}'
for k in 1 2; do $SCRATCH/envs/miniprot/bin/miniprot -t ${THREADS:-8} -I --outn=200 --outs=0.3 -p 0.3 --gff split_$a.$k.fa query_proteins.faa > out/$o.part$k.gff 2> out/$o.part$k.log; tail -1 out/$o.part$k.log; done
cat out/$o.part1.gff out/$o.part2.gff > out/$o.gff; rm -f out/$o.part?.gff split_$a.?.fa
