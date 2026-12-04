#!/bin/bash
# LOGIN NODE (transfer only): download old/new assemblies for the copy-number checks from NCBI FTP (parallel).
set -uo pipefail
W=$SCRATCH/AssemblyGeneLoss/copies/genomes; mkdir -p $W; cd $W
for acc in GCA_000001905.1 GCA_030014295.1 GCA_014332765.1 GCA_024166365.1 GCA_000308155.1 GCA_027574615.1 \
           GCA_000147115.1 GCA_000298275.1 GCA_054668755.1 GCA_015147995.1 GCA_030020955.1 GCA_004329385.1 GCA_041834305.1; do
  (
    p=${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}
    d=$(curl -s https://ftp.ncbi.nlm.nih.gov/genomes/all/$p/ | grep -o "href=\"${acc}_[^\"]*/\"" | head -1 | sed 's/href="//;s/\/"//')
    [ -z "$d" ] && { echo "NODIR $acc"; exit 0; }
    f=${d}_genomic.fna.gz
    [ -s $acc.fna.gz ] || curl -sS -o $acc.fna.gz https://ftp.ncbi.nlm.nih.gov/genomes/all/$p/$d/$f || echo "FAIL $acc"
    echo "$acc $d $(stat -c %s $acc.fna.gz 2>/dev/null)"
  ) &
done
wait
gzip -t *.fna.gz 2>&1 | head; ls -la; echo FETCH_DONE
