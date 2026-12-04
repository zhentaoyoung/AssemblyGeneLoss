#!/bin/bash
# LOGIN NODE (transfer only): download the first B bytes of each FASTQ mate for a few M. lucifugus WGS runs,
# all 10 files in parallel (EBI throughput to Hoffman2 is ~0.6 MB/s per stream). Compute nodes cannot reach
# ftp.sra.ebi.ac.uk (see compute_storage.md). Truncated gzip is handled by 'head' in tp53_popdepth_map.sh.
set -uo pipefail
W=$SCRATCH/AssemblyGeneLoss/tp53/pop; mkdir -p $W; cd $W
B=${B:-800000000}
pkill -u $USER -f 'ftp.sra.ebi.ac.uk/vol1/fastq' 2>/dev/null; rm -f *.part.fq.gz
for u in \
 SRR364/036/SRR36400836/SRR36400836 SRR364/041/SRR36400841/SRR36400841 SRR364/043/SRR36400843/SRR36400843 \
 SRR364/048/SRR36400848/SRR36400848 SRR115/015/SRR11515215/SRR11515215; do
  r=$(basename $u)
  for m in 1 2; do
    curl -sS -r 0-$((B-1)) -o ${r}_$m.part.fq.gz https://ftp.sra.ebi.ac.uk/vol1/fastq/${u}_$m.fastq.gz || echo "FAIL $r $m" &
  done
done
wait
ls -la; echo FETCH_DONE
