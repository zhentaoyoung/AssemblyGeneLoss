#!/bin/bash
# IN ALLOCATION: map partial WGS reads of several M. lucifugus individuals to the single-copy HiFi assembly
# (HLmyoLuc2) and measure read depth over TP53 (SUPER__17:13,425,826-13,430,173) versus flanking sequence.
# A real tandem duplication in an individual raises depth over the duplicated unit to ~1.5x (het) or ~2x (hom).
set -euo pipefail
W=$SCRATCH/AssemblyGeneLoss/tp53; cd $W; module load samtools/1.21
T=${THREADS:-8}
# 1. where does the DNA Zoo two-copy segment sit on HiFi? (asm-to-asm alignment of the DNA Zoo locus)
[ -s HLmyoLuc1.fa.fai ] || samtools faidx HLmyoLuc1.fa
[ -s HLmyoLuc2.fa.fai ] || samtools faidx HLmyoLuc2.fa
samtools faidx HLmyoLuc1.fa HiC_scaffold_14:10750000-11000000 > zoo_tp53_locus.fa
samtools faidx HLmyoLuc2.fa SUPER__17:13250000-13650000 > hifi_tp53_locus.fa
bin/minimap2 -cx asm10 --secondary=yes -N 10 hifi_tp53_locus.fa zoo_tp53_locus.fa 2>/dev/null \
  | cut -f1-12 | sort -k3,3n > zoo_vs_hifi_locus.paf
echo "== DNA Zoo locus (offset 10,750,000) vs HiFi locus (offset 13,250,000), blocks >= 2 kb"
awk '$11>=2000' zoo_vs_hifi_locus.paf
# 2. short-read depth
[ -s HLmyoLuc2.sr.mmi ] || bin/minimap2 -t $T -x sr -d HLmyoLuc2.sr.mmi HLmyoLuc2.fa 2> mmi.log
[ "${PREP_ONLY:-0}" = 1 ] && { echo PREP_DONE; exit 0; }
for r in SRR36400836 SRR36400841 SRR36400843 SRR36400848 SRR11515215; do
  [ -s pop/$r.locus.bam ] && continue
  # mates are truncated at different byte offsets: use the smaller complete-record count, minus the last (possibly partial) record
  l1=$( (zcat pop/${r}_1.part.fq.gz 2>/dev/null || true) | wc -l); l2=$( (zcat pop/${r}_2.part.fq.gz 2>/dev/null || true) | wc -l)
  NREADS=$(( ( (l1<l2 ? l1 : l2) / 4 ) - 1 )); echo "$r using $NREADS read pairs"
  bin/minimap2 -t $T -ax sr HLmyoLuc2.sr.mmi \
     <(zcat pop/${r}_1.part.fq.gz 2>/dev/null | head -n $((4*NREADS))) \
     <(zcat pop/${r}_2.part.fq.gz 2>/dev/null | head -n $((4*NREADS))) 2> pop/$r.mm2.log \
   | awk -F'\t' '/^@/ || ($3=="SUPER__17" && $4>12500000 && $4<14500000)' \
   | samtools sort -@2 -o pop/$r.locus.bam -
  samtools index pop/$r.locus.bam
done
# 3. depth in 2-kb windows over SUPER__17:12.5-14.5 Mb (MAPQ>=20)
for r in SRR36400836 SRR36400841 SRR36400843 SRR36400848 SRR11515215; do
  samtools depth -a -Q 20 -r SUPER__17:12500001-14500000 pop/$r.locus.bam \
   | awk -v r=$r '{w=int(($2-1)/2000)*2000+1; s[w]+=$3; n[w]++} END{for(w in s) print r"\t"w"\t"s[w]/n[w]}' \
   | sort -k2,2n > pop/$r.win2kb.tsv
done
echo DONE_POPDEPTH
