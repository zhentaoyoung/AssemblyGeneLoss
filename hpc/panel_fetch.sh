#!/bin/bash
# LOGIN NODE (transfer only): download assemblies for the same-individual panel and orca POLM checks from NCBI FTP.
set -uo pipefail
W=$SCRATCH/AssemblyGeneLoss/panel/genomes; mkdir -p $W; cd $W
for acc in GCA_007827085.1 GCA_007827085.3 GCA_027943515.1 GCA_060288135.1 GCA_004365275.1 GCA_026018925.2 \
           GCA_059578245.1 GCA_060252115.1 GCA_000331955.2 GCA_937001465.1 GCA_011762595.1; do
  (
    p=${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}
    d=$(curl -s https://ftp.ncbi.nlm.nih.gov/genomes/all/$p/ | grep -o "href=\"${acc}_[^\"]*/\"" | head -1 | sed 's/href="//;s/\/"//')
    [ -z "$d" ] && { echo "NODIR $acc"; exit 0; }
    [ -s $acc.fna.gz ] || curl -sS -o $acc.fna.gz https://ftp.ncbi.nlm.nih.gov/genomes/all/$p/$d/${d}_genomic.fna.gz || echo "FAIL $acc"
    echo "$acc $d $(stat -c %s $acc.fna.gz 2>/dev/null)"
  ) &
done
wait
echo FETCH_DONE
