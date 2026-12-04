#!/bin/bash
# LOGIN NODE (transfer only): download the old and new assembly of each of the 68 TOGA2 batch species
# (panel68_list.tsv: species, old/new, assembly name, source, NCBI accession, TOGA2 directory).
# NCBI accessions from the NCBI FTP (fast); assemblies without an accession as TOGA2 2bit (converted later in the allocation).
set -uo pipefail
W=$SCRATCH/AssemblyGeneLoss/panel68; mkdir -p $W/genomes; cd $W/genomes
fetch_ncbi() { acc=$1; out=$2
  p=${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}
  d=$(curl -s https://ftp.ncbi.nlm.nih.gov/genomes/all/$p/ | grep -o "href=\"${acc}_[^\"]*/\"" | head -1 | sed 's/href="//;s/\/"//')
  [ -z "$d" ] && { echo "NODIR $acc"; return; }
  curl -sS -o $out.part https://ftp.ncbi.nlm.nih.gov/genomes/all/$p/$d/${d}_genomic.fna.gz && gzip -t $out.part && mv $out.part $out || echo "FAIL $acc"; }
fetch_2bit() { d=$1; out=$2; a=$(echo $d | awk -F'__' '{print $3}')
  curl -sS -A "Mozilla/5.0" -o $out.part https://genome.senckenberg.de/download/TOGA2/Genomes/Mammalia/$d/$a.2bit && mv $out.part $out || echo "FAIL $d"; }
n=0
while IFS=$'\t' read sp tag name src acc dir; do
  if [ $src = ncbi ]; then out=$sp.$tag.fna.gz; [ -s $out ] || fetch_ncbi $acc $out &
  else out=$sp.$tag.2bit; [ -s $out ] || fetch_2bit $dir $out &
  fi
  n=$((n+1)); [ $((n % 8)) -eq 0 ] && wait
done < ../panel68_list.tsv
wait; ls | wc -l; du -sh .; echo FETCH68_DONE
