"""IN ALLOCATION: checks on the panel83 genomes (conserved-protein panel).
1. For every NCBI-sourced genome in genomes83/ (*.fna.gz), the first FASTA header must carry the accession listed in
   panel83_list.tsv (files hard-linked from the v1 download included).
2. Hipposideros armiger HLhipArm1: share of panel alignments ('intact' etc.) whose locus spans runs of N (gaps inside
   scaffolds), to test whether TOGA2's high missing-sequence count reflects intra-scaffold gaps that miniprot aligns over.
Usage: python3 panel83_check.py   (run in $SCRATCH/AssemblyGeneLoss/panel68)
"""
import csv, gzip, re, collections
L = list(csv.reader(open("panel83_list.tsv"), delimiter="\t"))
bad = 0; n = 0
for sp, tag, name, src, acc, d, reuse in L:
    if src != "ncbi": continue
    try:
        with gzip.open(f"genomes83/{name}.fna.gz", "rt") as f: h = f.readline()
    except FileNotFoundError: print("MISSING FILE", name); bad += 1; continue
    n += 1
    if acc.split(".")[0].replace("GCF_", "").replace("GCA_", "") not in h and not any(x in h for x in ("ASM", name)):
        print("HEADER?", sp, tag, name, acc, "|", h.strip()[:100])
print(f"ncbi files checked {n}; missing {bad}")
seq = {}; cur = None; buf = []
with gzip.open("genomes83/HLhipArm1.fna.gz", "rt") as f:
    for l in f:
        if l.startswith(">"):
            if cur: seq[cur] = "".join(buf)
            cur = l[1:].split()[0]; buf = []
        else: buf.append(l.strip())
    seq[cur] = "".join(buf)
tot = sum(len(s) for s in seq.values()); nn = sum(s.upper().count("N") for s in seq.values())
print(f"HLhipArm1: {len(seq)} sequences, {tot} bp, N {nn/tot:.4f}")
c = collections.Counter(); g = collections.Counter()
for r in csv.DictReader(open("panel83_per_gene.tsv"), delimiter="\t"):
    if r["assembly"] != "HLhipArm1" or not r["locus"]: continue
    m = re.match(r"(.+):(\d+)-(\d+)$", r["locus"]); ctg, s, e = m.group(1), int(m.group(2)), int(m.group(3))
    sub = seq.get(ctg, "")[s:e].upper(); runs = len(re.findall(r"N{10,}", sub))
    c[(r["class"], runs > 0)] += 1; g[r["class"]] += 1
for k in sorted(g): print(f"  {k:9s} n={g[k]:5d}  loci spanning a gap (>=10 N): {c[(k, True)]} ({c[(k, True)]/g[k]:.3f})")
