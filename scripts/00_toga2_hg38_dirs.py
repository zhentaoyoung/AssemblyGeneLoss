"""List the TOGA2 assembly directories that have a run with human hg38 as reference (input of 03b).

Usage: python 00_toga2_hg38_dirs.py RAW_DIR
Reads the public directory listing https://genome.senckenberg.de/download/TOGA2/TOGA2/reference_human_hg38/ and writes
one directory name per line to RAW_DIR/toga2/hg38_dirs.txt. The release list RAW_DIR/toga2/assemblies_and_species.tsv
is the file "assemblies_and_species.tsv" from https://genome.senckenberg.de/download/TOGA2/ (download it once by hand or
with curl). The listing changes when TOGA2 adds assemblies; the paper used the listing of 1 December 2026.
"""
import os, re, sys, urllib.request
raw = sys.argv[1]; out = os.path.join(raw, "toga2", "hg38_dirs.txt"); os.makedirs(os.path.dirname(out), exist_ok=True)
url = "https://genome.senckenberg.de/download/TOGA2/TOGA2/reference_human_hg38/"
html = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"}), timeout=120).read().decode()
dirs = sorted({d for d in re.findall(r'href="([^"/?][^"]*?)/"', html) if not d.startswith(("..", "http"))})
open(out, "w", encoding="utf-8", newline="\n").write("\n".join(dirs) + "\n")
print(f"{len(dirs)} directories written to {out}")
