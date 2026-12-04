#!/bin/bash
# Map Athar et al. 2025 Cas9-targeted ONT reads (SRR33213169, PRJNA1252734) to the two little brown bat
# assemblies used by TOGA2 (HLmyoLuc1 = DNA Zoo Myoluc2.0_HiC; HLmyoLuc2 = HiFi GCA_048340685.1) and
# report how reads cover the TP53 region(s). Run inside an interactive allocation (srun --overlap).
set -euo pipefail
W=$SCRATCH/AssemblyGeneLoss/tp53; mkdir -p $W/bin; cd $W
module load samtools/1.21 python/3.12.13 2>/dev/null || module load samtools/1.21
if [ ! -x bin/minimap2 ]; then
  curl -sL https://github.com/lh3/minimap2/releases/download/v2.28/minimap2-2.28_x64-linux.tar.bz2 | tar -xjf - -C bin --strip-components=1 minimap2-2.28_x64-linux/minimap2
fi
if [ ! -x bin/twoBitToFa ]; then
  curl -s -o bin/twoBitToFa https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/twoBitToFa && chmod +x bin/twoBitToFa
fi
bin/minimap2 --version
G=https://genome.senckenberg.de/download/TOGA2/Genomes/Mammalia
for pair in "HLmyoLuc1:Myotis_lucifugus__little_brown_bat__HLmyoLuc1" "HLmyoLuc2:Myotis_lucifugus__little_brown_bat__HLmyoLuc2__GCA_048340685.1"; do
  a=${pair%%:*}; d=${pair#*:}
  [ -s $a.fa ] || { curl -s -A "Mozilla/5.0" -o $a.2bit $G/$d/$a.2bit; bin/twoBitToFa $a.2bit $a.fa; }
done
[ -s SRR33213169.fq.gz ] || curl -s -o SRR33213169.fq.gz https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR332/069/SRR33213169/SRR33213169_1.fastq.gz
python3 - <<'PY'
import gzip
L=[len(s.strip()) for i,s in enumerate(gzip.open('SRR33213169.fq.gz','rt')) if i%4==1]
L.sort(); print('reads',len(L),'bases',sum(L),'max',L[-1],'n>50kb',sum(l>50000 for l in L),'n>20kb',sum(l>20000 for l in L),'top5',L[-5:])
PY
for a in HLmyoLuc1 HLmyoLuc2; do
  [ -s $a.bam ] || bin/minimap2 -t ${THREADS:-8} -ax map-ont -Y $a.fa SRR33213169.fq.gz 2> $a.mm2.log | samtools sort -@4 -o $a.bam -
  samtools index $a.bam
  samtools flagstat $a.bam | head -6
done
echo DONE_MAPPING
