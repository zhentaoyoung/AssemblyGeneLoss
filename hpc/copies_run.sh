#!/bin/bash
# IN ALLOCATION: align human query proteins (hpc/query_proteins.faa, uploaded next to this script) to each old/new assembly with miniprot and
# summarise copies per gene with copies_parse.py. Genomes come from copies_fetch.sh (login node).
set -euo pipefail
# GFFs are written to .part and renamed on success, so a failed run cannot leave a truncated GFF that later runs skip
#.
W=$SCRATCH/AssemblyGeneLoss/copies; cd $W; T=${THREADS:-8}
module load python/3.12.13 2>/dev/null || true
for g in genomes/*.fna.gz genomes/*.fa; do
  a=$(basename $g); a=${a%.fna.gz}; a=${a%.fa}
  [ -s out/$a.gff ] && continue; mkdir -p out
  $SCRATCH/envs/miniprot/bin/miniprot -t $T -I --outn=200 --outs=0.3 -p 0.3 --gff $g query_proteins.faa > out/$a.gff.part 2> out/$a.log \&\& mv out/$a.gff.part out/$a.gff
  echo "done $a"
done
python3 copies_parse.py out > copies_summary.tsv
echo DONE_COPIES
