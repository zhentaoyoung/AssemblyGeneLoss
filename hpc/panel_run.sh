#!/bin/bash
# IN ALLOCATION: align the conserved human protein panel (conserved_panel.faa, from scripts/15a) to each genome in
# genomes/ with miniprot (best hit per protein) and summarise frameshifts / premature stops with panel_parse.py.
set -euo pipefail
# GFFs are written to .part and renamed on success, so a failed run cannot leave a truncated GFF that later runs skip
#.
W=$SCRATCH/AssemblyGeneLoss/panel; cd $W; T=${THREADS:-8}; mkdir -p out
for g in genomes/*.fna.gz; do
  a=$(basename $g .fna.gz); [ -s out/$a.gff ] && continue
  gzip -t $g || { echo "BAD $g"; exit 1; }
  $SCRATCH/envs/miniprot/bin/miniprot -t $T -I --outn=1 --gff $g conserved_panel.faa > out/$a.gff.part 2> out/$a.log \&\& mv out/$a.gff.part out/$a.gff
  tail -1 out/$a.log
done
python3 panel_parse.py out conserved_panel.faa > panel_summary.tsv 2> panel_per_gene.tsv
echo DONE_PANEL
