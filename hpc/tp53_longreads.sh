#!/bin/bash
# List long Cas9 reads (>20 kb) aligned near TP53 in both bat assemblies (any MAPQ, incl. secondary/supplementary),
# and where the >110 kb reads align. Run inside the allocation after tp53_cas9_map.sh.
set -euo pipefail
cd $SCRATCH/AssemblyGeneLoss/tp53; module load samtools/1.21
echo "== DNA Zoo HiC_scaffold_14:10.6-11.15 Mb, reads >20 kb"
samtools view HLmyoLuc1.bam HiC_scaffold_14:10600000-11150000 | python3 tp53_report.py | awk -F'\t' 'NR==1 || $7>20000' | cut -c1-400
echo "== HiFi SUPER__17:13.15-13.7 Mb, reads >20 kb"
samtools view HLmyoLuc2.bam SUPER__17:13150000-13700000 | python3 tp53_report.py | awk -F'\t' 'NR==1 || $7>20000' | cut -c1-400
for a in HLmyoLuc1 HLmyoLuc2; do
  echo "== $a: primary alignments of reads >110 kb (name ref pos mapq len)"
  samtools view -F 0x900 $a.bam | awk 'length($10)>110000 {print $1, $3, $4, $5, length($10)}'
done
