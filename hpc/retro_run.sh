#!/bin/bash
# IN ALLOCATION: map species-specific parent CDS (retro_queries/<Species>.fa, from scripts/18a) to the old and new
# assembly of each species with minimap2 splice mode, then classify intronless hits by identity (retro_parse.py).
set -euo pipefail
W=${RETRO_DIR:-$SCRATCH/AssemblyGeneLoss/retro}; cd $W; T=${THREADS:-8}; mkdir -p out
MM=$SCRATCH/AssemblyGeneLoss/tp53/bin/minimap2; C=$SCRATCH/AssemblyGeneLoss/copies/genomes; P=$SCRATCH/AssemblyGeneLoss/panel/genomes
while read sp tag g; do
  o=out/${sp}.${tag}.paf; [ -s $o ] && continue
  # write to a temporary file and rename only on success
  $MM -t $T -c -x splice --secondary=yes -N 300 -p 0.1 -I 6g --split-prefix tmp_${sp}_${tag} $g retro_queries/${sp}.fa > $o.tmp 2> out/${sp}.${tag}.log && mv $o.tmp $o
  echo "done $sp $tag $(wc -l < $o)"
done <<LIST
Loxodonta_africana old $C/GCA_000001905.1.fna.gz
Loxodonta_africana new $C/GCA_030014295.1.fna.gz
Elephas_maximus old $C/GCA_014332765.1.fna.gz
Elephas_maximus new $C/GCA_024166365.1.fna.gz
Eptesicus_fuscus old $C/GCA_000308155.1.fna.gz
Eptesicus_fuscus new $C/GCA_027574615.1.fna.gz
Myotis_lucifugus old $C/GCA_000147115.1.fna.gz
Myotis_lucifugus new $SCRATCH/AssemblyGeneLoss/tp53/HLmyoLuc2.fa
Dugong_dugon old $C/GCA_015147995.1.fna.gz
Dugong_dugon new $C/GCA_030020955.1.fna.gz
Megaptera_novaeangliae old $C/GCA_004329385.1.fna.gz
Megaptera_novaeangliae new $C/GCA_041834305.1.fna.gz
Peromyscus_californicus old $P/GCA_007827085.1.fna.gz
Peromyscus_californicus new $P/GCA_007827085.3.fna.gz
LIST
python3 retro_parse.py out > retro_summary.tsv
echo DONE_RETRO
