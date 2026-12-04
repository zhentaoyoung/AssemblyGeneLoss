"""Gene-level features for the pooled false-loss model across the 68-species TOGA2 batch.

Usage: python 16a_gene_features.py RAW_DIR DERIVED_DIR
Inputs : DERIVED_DIR/toga2_batch/<species>.genes.tsv (04), DERIVED_DIR/toga2_batch_summary.tsv (05),
         RAW_DIR/toga2/hg38/<new assembly dir>/nucleotide.fa.gz (08), RAW_DIR/toga2/assemblies_and_species.tsv,
         RAW_DIR/external/toga2_ref_hg38/hg38/hg38.toga.transcripts.bed (TOGA2 GitHub reference annotation)
Output : DERIVED_DIR/gene_level_false_loss.tsv.gz  (species, ref_gene, symbol, y, gc3_new, cds_len_new, n_exons_hs, cds_len_hs)
y = 1 if the gene is L or UL in the old assembly and FI/I in the new one; y = 0 if FI/I in both; other genes dropped.
Human features come from the reference transcript with the longest CDS (keyed by reference gene id); gc3_new/cds_len_new
from the longest ORTHOLOGOUS, in-frame TOGA2 CDS projection in the species' new assembly (agl_common);
genes without one (or < 150 nt) get NA.
"""
import csv, gzip, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from agl_common import best_ortholog_cds, gc3 as gc3_of
raw, der = sys.argv[1], sys.argv[2]
ref = os.path.join(raw, "external", "toga2_ref_hg38", "hg38")
tx2gene = {}  # transcript#SYMBOL -> ENSG (reference isoform table)
for l in open(os.path.join(ref, "hg38.toga.isoforms.tsv")):
    g, tx = l.rstrip("\n").split("\t")[:2]; tx2gene[tx] = g
hs = {}  # reference gene id -> (n_coding_exons, cds_len) of its longest-CDS transcript (keyed by gene id)
for l in open(os.path.join(ref, "hg38.toga.transcripts.bed")):
    c = l.rstrip("\n").split("\t"); gid = tx2gene.get(c[3]); ts, te = int(c[6]), int(c[7]); s0 = int(c[1])
    if gid is None: continue
    ex = 0; cds = 0
    for size, start in zip(c[10].rstrip(",").split(","), c[11].rstrip(",").split(",")):
        a = s0 + int(start); b = a + int(size); ov = min(b, te) - max(a, ts)
        if ov > 0: ex += 1; cds += ov
    if cds and cds > hs.get(gid, (0, 0))[1]: hs[gid] = (ex, cds)

T = {t["Assembly name"]: t["Directory Name"] for t in csv.DictReader(open(os.path.join(raw, "toga2", "assemblies_and_species.tsv"), encoding="utf-8"), delimiter="\t")}
R = list(csv.DictReader(open(os.path.join(der, "toga2_batch_summary.tsv"), encoding="utf-8"), delimiter="\t"))
out = gzip.open(os.path.join(der, "gene_level_false_loss.tsv.gz"), "wt", encoding="utf-8", newline="\n")
out.write("species\tref_gene\tsymbol\ty\tgc3_new\tcds_len_new\tn_exons_hs\tcds_len_hs\n")
n_rows = 0
for r in R:
    sp = r["species"]; keep = {}   # keyed by reference gene id
    for g in csv.DictReader(open(os.path.join(der, "toga2_batch", sp.replace(" ", "_") + ".genes.tsv"), encoding="utf-8"), delimiter="\t"):
        o, n = g["status_old"], g["status_new"]
        if n not in ("FI", "I"): continue
        if o in ("L", "UL"): keep[g["ref_gene"]] = (g["symbol"], 1)
        elif o in ("FI", "I"): keep[g["ref_gene"]] = (g["symbol"], 0)
    best = best_ortholog_cds(os.path.join(raw, "toga2", "hg38", T[r["new_assembly"]]))   # orthologous, in frame
    for gid, (sym, y) in keep.items():
        s = best.get(gid, "")
        g3 = f"{gc3_of(s):.4f}" if s else "NA"
        ex, cl = hs.get(gid, ("NA", "NA"))
        out.write(f"{sp}\t{gid}\t{sym}\t{y}\t{g3}\t{len(s) if s else 'NA'}\t{ex}\t{cl}\n"); n_rows += 1
    print(sp, len(keep), flush=True)
out.close(); print("rows", n_rows)
