"""Classify miniprot copies (hpc/copies_parse.py output) and compare old vs new assemblies per species.

Usage: python 11_copies_compare.py COPIES_SUMMARY_TSV OUT_TSV
Locus classes (from loci_cov50 = contig:start-end:coverage:identity:Nexons):
  full   coverage >= 0.80, identity >= 0.70, >= 2 exons    (intact parental-like copy)
  retro  coverage >= 0.80, identity >= 0.55, exactly 1 exon (intronless retrocopy-like)
  other  everything else at coverage >= 0.5 (partial hits, paralog domains such as TP63/TP73 DBD)
Identity is to the HUMAN query protein, so thresholds are deliberately loose; the comparison of interest
is old vs new assembly of the same species with identical settings.
"""
import collections, csv, sys

src, out = sys.argv[1], sys.argv[2]
SP = {"GCA_000001905.1": ("Loxodonta africana", "old", "Loxafr3.0"), "GCA_030014295.1": ("Loxodonta africana", "new", "mLoxAfr1.hap2"),
      "GCA_014332765.1": ("Elephas maximus", "old", "ASM1433276v1"), "GCA_024166365.1": ("Elephas maximus", "new", "mEleMax1"),
      "GCA_000308155.1": ("Eptesicus fuscus", "old", "EptFus1.0"), "GCA_027574615.1": ("Eptesicus fuscus", "new", "DD_ASM_mEF"),
      "GCA_000147115.1": ("Myotis lucifugus", "old", "Myoluc2.0"), "HLmyoLuc1": ("Myotis lucifugus", "old_dnazoo", "Myoluc2.0_HiC"),
      "HLmyoLuc2": ("Myotis lucifugus", "new", "mMyoLuc1 (HiFi)"),
      "GCA_015147995.1": ("Dugong dugon", "old", "D_dugong_scaffold_01"), "GCA_030020955.1": ("Dugong dugon", "new", "mDugDug1.hap2"),
      "GCA_004329385.1": ("Megaptera novaeangliae", "old", "megNov1"), "GCA_041834305.1": ("Megaptera novaeangliae", "new", "ASM4183430v1"),
      "GCA_000298275.1": ("Orycteropus afer", "old", "OryAfe1.0"), "GCA_054668755.1": ("Orycteropus afer", "new_EXCLUDED", "mOryAfe1.hap2")}

def classify(loci):
    c = collections.Counter()
    for l in filter(None, loci.split(";")):
        ctg_pos, cov, ident, ex = l.rsplit(":", 3)
        cov, ident, ex = float(cov), float(ident), int(ex.replace("ex", ""))
        if cov >= 0.8 and ident >= 0.70 and ex >= 2: c["full"] += 1
        elif cov >= 0.8 and ident >= 0.55 and ex == 1: c["retro"] += 1   # intronless only
        else: c["other"] += 1
    return c

rows = []
for r in csv.DictReader(open(src, encoding="utf-8"), delimiter="\t"):
    if r["assembly"] not in SP: continue
    sp, ver, name = SP[r["assembly"]]; c = classify(r["loci_cov50"])
    rows.append({"species": sp, "version": ver, "assembly": name, "accession": r["assembly"], "gene": r["gene"],
                 "full": c["full"], "retro": c["retro"], "other": c["other"], "best_identity": r["best_identity"]})
rows.sort(key=lambda r: (r["species"], r["gene"], r["version"]))
with open(out, "w", encoding="utf-8", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
genes = ["TP53", "LIF", "STK11", "SIAH1", "BRD7", "GTF2F1", "TPM3", "PRMT2", "SLC25A6", "NOX5"]
print("cell = full/retro  (other partial hits not shown)")
print("species".ljust(24) + "version".ljust(14) + "".join(g.rjust(9) for g in genes))
key = collections.OrderedDict()
for r in rows: key.setdefault((r["species"], r["version"]), {})[r["gene"]] = r
for (sp, ver), d in key.items():
    print(sp[:23].ljust(24) + ver.ljust(14) + "".join((f'{d[g]["full"]}/{d[g]["retro"]}' if g in d else "-").rjust(9) for g in genes))
