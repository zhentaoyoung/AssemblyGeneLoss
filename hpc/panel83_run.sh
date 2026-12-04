#!/bin/bash
# IN ALLOCATION: convert TOGA2 2bit genomes to FASTA, run the conserved protein panel (miniprot, best hit per protein)
# on every genome in genomes/, two genomes at a time, then summarise with panel_parse.py.
set -uo pipefail
W=$SCRATCH/AssemblyGeneLoss/panel68; cd $W; mkdir -p out83
cp -n $SCRATCH/AssemblyGeneLoss/panel/conserved_panel.faa $SCRATCH/AssemblyGeneLoss/panel/panel_parse.py .
TB=$SCRATCH/AssemblyGeneLoss/tp53/bin/twoBitToFa; MP=$SCRATCH/envs/miniprot/bin/miniprot
for b in genomes83/*.2bit; do [ -e "$b" ] || continue; f=${b%.2bit}.fa; [ -s $f ] || $TB $b $f; done
run1() { g=$1; a=$(basename $g); a=${a%.fna.gz}; a=${a%.fa}
  [ -s out83/$a.gff ] && return
  $MP -t ${THREADS:-8} -I --outn=1 --gff $g conserved_panel.faa > out83/$a.gff.part 2> out83/$a.log && mv out83/$a.gff.part out83/$a.gff
  echo "$a $(tail -1 out83/$a.log | grep -o 'Peak RSS: [0-9.]* GB')"; }
# LIST=<file> runs only the genomes listed there (used to split the work across two allocations)
if [ -n "${LIST:-}" ]; then GL=$LIST; else GL=genome_list.txt; ls genomes83/*.fna.gz genomes83/*.fa 2>/dev/null > $GL; fi
i=0; while read g; do run1 $g & i=$((i+1)); [ $((i % ${PAR:-2})) -eq 0 ] && wait; done < $GL; wait
# fail loudly: every listed genome must have a GFF, and the parser must succeed
miss=0; while read g; do a=$(basename $g); a=${a%.fna.gz}; a=${a%.fa}; [ -s out83/$a.gff ] || { echo "NO GFF: $a"; miss=$((miss+1)); }; done < ${GL:-genome_list.txt}
python3 panel_parse.py out83 conserved_panel.faa > panel83_summary.tsv.part 2> panel83_per_gene.tsv.part || { echo "panel_parse failed"; exit 1; }
mv panel83_summary.tsv.part panel83_summary.tsv; mv panel83_per_gene.tsv.part panel83_per_gene.tsv
[ $miss -eq 0 ] || { echo "$miss genomes without GFF"; exit 1; }
echo "genomes $(wc -l < $GL) gff $(ls out83/*.gff | wc -l)"; echo DONE_PANEL68
