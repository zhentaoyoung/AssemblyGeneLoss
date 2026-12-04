#!/bin/bash
# LOGIN NODE (transfer only): assemblies for the 83-species matched pairs (panel83_list.tsv: species, old/new,
# assembly name, source, accession, TOGA2 dir, reuse flag). Files are stored by ASSEMBLY NAME in genomes83/.
# If the v1 download (genomes/<species>.<tag>.*) is the same assembly, it is hard-linked instead of re-downloaded.
set -uo pipefail
W=$SCRATCH/AssemblyGeneLoss/panel68; mkdir -p $W/genomes83; cd $W/genomes83
fetch_ncbi() { acc=$1; out=$2; p=${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}
  d=$(curl -s https://ftp.ncbi.nlm.nih.gov/genomes/all/$p/ | grep -o "href=\"${acc}_[^\"]*/\"" | head -1 | sed 's/href="//;s/\/"//')
  [ -z "$d" ] && { echo "NODIR $acc"; return; }
  curl -sS -o $out.part https://ftp.ncbi.nlm.nih.gov/genomes/all/$p/$d/${d}_genomic.fna.gz && gzip -t $out.part && mv $out.part $out || echo "FAIL $acc"; }
# 2bit downloads are checked against the server's Content-Length and resumed if short (a truncated file once went
# unnoticed: old aardvark assembly, 2026-12-02)
fetch_2bit() { d=$1; out=$2; a=$(echo $d | awk -F'__' '{print $3}'); u=https://genome.senckenberg.de/download/TOGA2/Genomes/Mammalia/$d/$a.2bit
  sz=$(curl -sI -A "Mozilla/5.0" $u | awk 'tolower($1)=="content-length:"{print $2+0}')
  for k in 1 2 3; do curl -sS -C - -A "Mozilla/5.0" -o $out.part $u; [ "$(stat -c %s $out.part)" = "$sz" ] && break; sleep 20; done
  [ "$(stat -c %s $out.part)" = "$sz" ] && mv $out.part $out || echo "FAIL $d (size $(stat -c %s $out.part) of $sz)"; }
# a reused (already present or hard-linked) file must pass an integrity check
ok_file() { case $1 in *.gz) gzip -t $1 2>/dev/null ;; *.2bit) [ "$(head -c 4 $1 | od -An -tx1 | tr -d ' ')" = "4327411a" ] ;; esac; }
n=0
while IFS=$'\t' read sp tag name src acc dir reuse; do
  ext=fna.gz; [ $src = 2bit ] && ext=2bit; out=$name.$ext
  if [ -s $out ]; then ok_file $out && continue; echo "BAD existing $out, re-fetching"; rm -f $out; fi
  if [ -n "$reuse" ] && [ -s ../genomes/$sp.$tag.$ext ]; then ln ../genomes/$sp.$tag.$ext $out; continue; fi
  if [ $src = ncbi ]; then fetch_ncbi $acc $out & else fetch_2bit $dir $out & fi
  n=$((n+1)); [ $((n % 8)) -eq 0 ] && wait
done < ../panel83_list.tsv
wait; echo "files $(ls | grep -v part | wc -l)"; echo FETCH83_DONE
