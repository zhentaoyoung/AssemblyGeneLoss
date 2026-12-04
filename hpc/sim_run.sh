#!/bin/bash
# IN ALLOCATION: known-answer simulation. Inject 1-bp indels into the HiFi little brown bat assembly (HLmyoLuc2) at
# rates 2e-5 and 1e-4 per base, then align the conserved protein panel with miniprot (as in panel_run.sh) and parse.
set -euo pipefail
# GFFs are written to .part and renamed on success, so a failed run cannot leave a truncated GFF that later runs skip
#.
W=$SCRATCH/AssemblyGeneLoss/sim; mkdir -p $W/genomes $W/out; cd $W; T=${THREADS:-8}
G=$SCRATCH/AssemblyGeneLoss/tp53/HLmyoLuc2.fa
cp -n $SCRATCH/AssemblyGeneLoss/panel/conserved_panel.faa $SCRATCH/AssemblyGeneLoss/panel/panel_parse.py .
ln -sf $G genomes/rate0.fa
for r in 2e-5 1e-4; do [ -s genomes/rate$r.fa ] || python3 sim_mutate.py $G genomes/rate$r.fa $r 1; done
for g in genomes/*.fa; do
  a=$(basename $g .fa); [ -s out/$a.gff ] && continue
  $SCRATCH/envs/miniprot/bin/miniprot -t $T -I --outn=1 --gff $g conserved_panel.faa > out/$a.gff.part 2> out/$a.log \&\& mv out/$a.gff.part out/$a.gff; tail -1 out/$a.log
done
python3 panel_parse.py out conserved_panel.faa > sim_summary.tsv 2> sim_per_gene.tsv
cat sim_summary.tsv; echo DONE_SIM
