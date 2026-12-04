#!/bin/bash
# IN SECOND ALLOCATION: convert any remaining 2bit genomes, then run the panel on genomes NOT in the first run's list
# (genome_list.txt), using panel83_run_b.sh with LIST=list_b.txt.
set -uo pipefail
cd $SCRATCH/AssemblyGeneLoss/panel68
TB=$SCRATCH/AssemblyGeneLoss/tp53/bin/twoBitToFa
for b in genomes83/*.2bit; do f=${b%.2bit}.fa; [ -s $f ] || $TB $b $f; done
ls genomes83/*.fna.gz genomes83/*.fa > all_list.txt
grep -v -x -F -f genome_list.txt all_list.txt > list_b.txt; echo "list_b: $(wc -l < list_b.txt)"
LIST=list_b.txt THREADS=4 PAR=2 bash panel83_run_b.sh
