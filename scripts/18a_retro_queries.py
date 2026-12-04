"""Parent-gene CDS queries for the retrocopy age analysis (old vs new assembly, same query per species).

Usage: python 18a_retro_queries.py RAW_DIR DERIVED_DIR OUT_DIR
Genes : the 200 genes with the most TOGA2 processed-pseudogene loci summed over the 68-species batch
        (DERIVED_DIR/toga2_pseudogenes_by_gene.tsv, from 13) plus TP53, restricted to genes with >= 2 coding exons
        in the human reference (RAW_DIR/external/toga2_ref_hg38/hg38/hg38.toga.transcripts.bed) so that the parent
        (spliced) and retrocopies (intronless) can be told apart.
Query : for each species, the longest ORTHOLOGOUS TOGA2 CDS projection (header with exactly 3 '#'-fields, i.e. not
        '#retro'/'#paralog') of each gene in that species' NEW assembly (hg38-reference run,
        RAW_DIR/toga2/hg38/<dir>/nucleotide.fa.gz; downloaded if missing). Gap characters removed.
Output: OUT_DIR/<Species_name>.fa and OUT_DIR/retro_genes.txt
"""
import collections, csv, gzip, os, sys, urllib.request

raw, der, out = sys.argv[1:4]; os.makedirs(out, exist_ok=True)
SPECIES = {  # species -> TOGA2 directory of the NEW assembly (hg38 reference)
    "Loxodonta_africana": "Loxodonta_africana__African_savanna_elephant__HLloxAfr5A__GCA_030014295.1",
    "Elephas_maximus": "Elephas_maximus_indicus__Asiatic_elephant__HLeleMax2__GCA_024166365.1",
    "Eptesicus_fuscus": "Eptesicus_fuscus__big_brown_bat__HLeptFus3__GCF_027574615.1",
    "Myotis_lucifugus": "Myotis_lucifugus__little_brown_bat__HLmyoLuc2__GCA_048340685.1",
    "Dugong_dugon": "Dugong_dugon__Dugong__HLdugDugo3A__GCA_030035585.1",
    "Megaptera_novaeangliae": "Megaptera_novaeangliae__Humpback_whale__HLmegNova3__GCA_041834305.1",
    "Peromyscus_californicus": "Peromyscus_californicus_insignis__California_mouse__HLperCalIns3__GCF_007827085.1"}
T = {t["Directory Name"] for t in csv.DictReader(open(os.path.join(raw, "toga2", "assemblies_and_species.tsv"), encoding="utf-8"), delimiter="\t")}
for sp, d in SPECIES.items():
    if d not in T: sys.exit(f"TOGA2 directory not found for {sp}: {d}")

exons = {}
for l in open(os.path.join(raw, "external", "toga2_ref_hg38", "hg38", "hg38.toga.transcripts.bed")):
    c = l.split("\t"); sym = c[3].split("#")[1]; ts, te, s0 = int(c[6]), int(c[7]), int(c[1])
    n = sum(1 for size, st in zip(c[10].rstrip(",").split(","), c[11].rstrip(",").split(","))
            if min(s0 + int(st) + int(size), te) - max(s0 + int(st), ts) > 0)
    exons[sym] = max(exons.get(sym, 0), n)
tot = collections.Counter()
for r in csv.DictReader(open(os.path.join(der, "toga2_pseudogenes_by_gene.tsv"), encoding="utf-8"), delimiter="\t"):
    tot[r["gene"]] += int(r["n_old"]) + int(r["n_new"])
genes = [g for g, _ in tot.most_common() if exons.get(g, 0) >= 2][:200]
if "TP53" not in genes: genes.append("TP53")
open(os.path.join(out, "retro_genes.txt"), "w").write("\n".join(genes) + "\n")
print("genes:", len(genes), "e.g.", genes[:10])

for sp, d in SPECIES.items():
    fa = os.path.join(raw, "toga2", "hg38", d, "nucleotide.fa.gz")
    if not (os.path.exists(fa) and os.path.getsize(fa) > 1e6):
        os.makedirs(os.path.dirname(fa), exist_ok=True)
        req = urllib.request.Request(f"https://genome.senckenberg.de/download/TOGA2/TOGA2/reference_human_hg38/{d}/nucleotide.fa.gz", headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=900) as u, open(fa + ".part", "wb") as w: w.write(u.read())
        os.replace(fa + ".part", fa)
    best = {}; h = None; seq = []
    def flush():
        if h is None: return
        f = h.split("#"); sym = f[1] if len(f) > 1 else ""
        # orthologous projections only: exactly 3 '#'-fields (transcript#symbol#projection); '#retro' and '#paralog'
        # projections are excluded
        if sym in genes and len(f) == 3:
            s = "".join(seq).upper().replace("-", "")
            if len(s) > len(best.get(sym, "")): best[sym] = s
    for line in gzip.open(fa, "rt"):
        if line.startswith(">"): flush(); h, seq = line[1:].strip(), []
        else: seq.append(line.strip())
    flush()
    with open(os.path.join(out, sp + ".fa"), "w", newline="\n") as f:
        for g in genes:
            if g in best and len(best[g]) >= 150: f.write(f">{g}\n{best[g]}\n")
    print(sp, "queries:", sum(1 for g in genes if g in best and len(best[g]) >= 150))
