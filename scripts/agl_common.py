"""Shared helpers for AssemblyGeneLoss scripts (keep one copy of each function here).

best_ortholog_cds(toga_dir) -> {ref_gene: cds}
    For one TOGA2 output folder (with nucleotide.fa.gz and orthology_classification.tsv), return the longest
    ORTHOLOGOUS CDS projection per reference gene:
      - only headers with exactly three '#'-fields (transcript#symbol#projection); '#retro'/'#paralog' are excluded;
      - gap characters '-' removed; sequences whose length is not a multiple of 3 are skipped (frame not reliable);
      - keyed by reference gene id (t_gene from orthology_classification.tsv), not by symbol, so genes sharing a
        symbol are not merged.
gc3(seq) -> GC fraction at codon position 3 (seq assumed in frame).
"""
import csv, gzip, os


def best_ortholog_cds(toga_dir, min_len=150):
    tx2gene = {}
    for r in csv.DictReader(open(os.path.join(toga_dir, "orthology_classification.tsv"), encoding="utf-8"), delimiter="\t"):
        tx2gene[r["t_transcript"]] = r["t_gene"]
    best = {}
    h, seq = None, []

    def flush():
        if h is None: return
        f = h.split("#")
        if len(f) != 3: return
        g = tx2gene.get(f[0] + "#" + f[1])
        if g is None: return
        s = "".join(seq).upper().replace("-", "")
        if len(s) < min_len or len(s) % 3: return
        if len(s) > len(best.get(g, "")): best[g] = s
    for line in gzip.open(os.path.join(toga_dir, "nucleotide.fa.gz"), "rt"):
        if line.startswith(">"):
            flush(); h, seq = line[1:].strip(), []
        else:
            seq.append(line.strip())
    flush()
    return best


def gc3(s):
    t = s[2::3]
    return (t.count("G") + t.count("C")) / len(t) if t else float("nan")
