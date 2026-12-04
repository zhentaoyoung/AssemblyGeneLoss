"""Look up published claim genes in every TOGA2 assembly of a species (old to new), for a given reference.

Usage: python 12_claim_genes_toga2.py RAW_DIR REFERENCE CLAIMS_TSV OUT_TSV
REFERENCE : TOGA2 reference folder, e.g. reference_human_hg38 or reference_mouse_mm10
CLAIMS_TSV: columns claim, species (binomial), genes (comma-separated symbols as named in the reference annotation)
Downloads loss_summary.tsv and orthology_classification.tsv for each assembly into RAW_DIR/toga2/<ref-short>/<dir>/
(skipped if present) and writes one row per claim x assembly x gene with status and orthology class,
assemblies ordered by contig N50 (lowest = oldest/poorest first).
"""
import csv, os, sys, urllib.request

raw, ref, claims, out = sys.argv[1:5]
short = {"reference_human_hg38": "hg38", "reference_mouse_mm10": "mm10"}.get(ref, ref)
BASE = f"https://genome.senckenberg.de/download/TOGA2/TOGA2/{ref}/"
T = [t for t in csv.DictReader(open(os.path.join(raw, "toga2", "assemblies_and_species.tsv"), encoding="utf-8"), delimiter="\t")
     if t["Taxonomic Lineage"].startswith("Mammalia")]
def n50(t):
    try: return int(t["contig N50 (bp)"])
    except Exception: return -1
listing = urllib.request.urlopen(urllib.request.Request(BASE, headers={"User-Agent": "Mozilla/5.0"}), timeout=120).read().decode()

def load(d):
    o = os.path.join(raw, "toga2", short, d); os.makedirs(o, exist_ok=True)
    for f in ("loss_summary.tsv", "orthology_classification.tsv"):
        p = os.path.join(o, f)
        if not (os.path.exists(p) and os.path.getsize(p) > 1000):
            req = urllib.request.Request(BASE + d + "/" + f, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=900) as r, open(p + ".part", "wb") as w: w.write(r.read())
            os.replace(p + ".part", p)
    status = {r["entry"]: r["status"] for r in csv.DictReader(open(os.path.join(o, "loss_summary.tsv"), encoding="utf-8"), delimiter="\t") if r["level"] == "GENE"}
    sym, orth = {}, {}
    for r in csv.DictReader(open(os.path.join(o, "orthology_classification.tsv"), encoding="utf-8"), delimiter="\t"):
        p = r["t_transcript"].split("#")
        if len(p) > 1: sym.setdefault(p[1].upper(), set()).add(r["t_gene"])
        orth.setdefault(r["t_gene"], set()).add(r["orthology_class"])
    return status, sym, orth

rows = []
for c in csv.DictReader(open(claims, encoding="utf-8"), delimiter="\t"):
    asm = sorted([t for t in T if " ".join(t["Species"].split()[:2]) == c["species"] and f'href="{t["Directory Name"]}/"' in listing], key=n50)
    for t in asm:
        status, sym, orth = load(t["Directory Name"])
        for g in c["genes"].split(","):
            ids = sorted(sym.get(g.strip().upper(), []))
            rows.append({"claim": c["claim"], "species": c["species"], "assembly": t["Assembly name"], "accession": t["NCBI accession"],
                         "source": t["Source of assembly"], "contig_n50": n50(t), "gene": g.strip(),
                         "status": "/".join(status.get(i, "?") for i in ids) or "not_in_reference",
                         "orthology": "/".join(",".join(sorted(orth.get(i, []))) for i in ids)})
with open(out, "w", encoding="utf-8", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
cur = None
for r in rows:
    k = (r["claim"], r["species"], r["assembly"])
    if k != cur:
        cur = k; print(f'\n{r["claim"]} | {r["species"]} | {r["assembly"]} ({r["source"]}, contig N50 {r["contig_n50"]:,})', end=": ")
    print(f'{r["gene"]}={r["status"]}', end=" ")
print()
