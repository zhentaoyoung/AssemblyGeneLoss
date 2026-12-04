#!/bin/bash
# IN ALLOCATION: convert TOGA2 2bit genomes to FASTA, run the conserved protein panel (miniprot, best hit per protein)
# on every genome in genomes/, two genomes at a time, then summarise with panel_parse.py.
set -uo pipefail
W=$SCRATCH/AssemblyGeneLoss/panel68; cd $W; mkdir -p out
cp -n $SCRATCH/AssemblyGeneLoss/panel/conserved_panel.faa $SCRATCH/AssemblyGeneLoss/panel/panel_parse.py .
TB=$SCRATCH/AssemblyGeneLoss/tp53/bin/twoBitToFa; MP=$SCRATCH/envs/miniprot/bin/miniprot
for b in genomes/*.2bit; do [ -e "$b" ] || continue; f=${b%.2bit}.fa; [ -s $f ] || $TB $b $f; done
run1() { g=$1; a=$(basename $g); a=${a%.fna.gz}; a=${a%.fa}
  [ -s out/$a.gff ] && return
  $MP -t ${THREADS:-8} -I --outn=1 --gff $g conserved_panel.faa > out/$a.gff.part 2> out/$a.log && mv out/$a.gff.part out/$a.gff
  echo "$a $(tail -1 out/$a.log | grep -o 'Peak RSS: [0-9.]* GB')"; }
ls genomes/*.fna.gz genomes/*.fa 2>/dev/null > genome_list.txt
i=0; while read g; do run1 $g & i=$((i+1)); [ $((i % ${PAR:-2})) -eq 0 ] && wait; done < genome_list.txt; wait
python3 panel_parse.py out conserved_panel.faa > panel68_summary.tsv 2> panel68_per_gene.tsv
echo "genomes $(wc -l < genome_list.txt) gff $(ls out/*.gff | wc -l)"; echo DONE_PANEL68
