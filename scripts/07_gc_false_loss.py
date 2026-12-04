"""GC content of genes falsely called lost in an old assembly, measured on the new assembly's TOGA2 CDS.

Usage: python 07_gc_false_loss.py GENES_TSV NEW_TOGA2_DIR OUT_JSON
GENES_TSV: <prefix>.genes.tsv from 04_compare_toga2_pair.py
Classes (by gene symbol): false_loss = old L or UL, new FI/I; both_intact = FI/I in both; lost_both = L in both.
Per gene (reference gene id), GC and GC3 come from the longest ORTHOLOGOUS, in-frame TOGA2 CDS projection in the new
assembly (agl_common.best_ortholog_cds).
Reports medians and a two-sided Mann-Whitney U test (normal approximation) false_loss vs both_intact.
"""
import csv, gzip, json, math, os, statistics as st, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from agl_common import best_ortholog_cds, gc3
genes_tsv, toga_dir, out = sys.argv[1], sys.argv[2], sys.argv[3]
cls = {}   # keyed by reference gene id
for r in csv.DictReader(open(genes_tsv, encoding="utf-8"), delimiter="\t"):
    o, n, g = r["status_old"], r["status_new"], r["ref_gene"]
    if o in ("L", "UL") and n in ("FI", "I"): cls[g] = "false_loss"
    elif o in ("FI", "I") and n in ("FI", "I"): cls[g] = "both_intact"
    elif o == "L" and n == "L": cls[g] = "lost_both"
best = best_ortholog_cds(toga_dir)   # orthologous projections only, in frame, >= 150 nt
def gc(s): return (s.count("G") + s.count("C")) / max(len(s), 1)
vals = {k: {"gc": [], "gc3": []} for k in ("false_loss", "both_intact", "lost_both")}
for g, s in best.items():
    if g not in cls: continue
    vals[cls[g]]["gc"].append(gc(s)); vals[cls[g]]["gc3"].append(gc3(s))

def mwu(a, b):
    allv = sorted([(x, 0) for x in a] + [(x, 1) for x in b]); ranks = {}
    i = 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1][0] == allv[i][0]: j += 1
        for k in range(i, j + 1): ranks[k] = (i + j) / 2 + 1
        i = j + 1
    ra = sum(ranks[k] for k, (x, g) in enumerate(allv) if g == 0)
    n1, n2 = len(a), len(b); u = ra - n1 * (n1 + 1) / 2; mu = n1 * n2 / 2; sd = math.sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
    z = (u - mu) / sd; p = math.erfc(abs(z) / math.sqrt(2))
    return {"U": u, "z": round(z, 2), "p": p, "auc": round(u / (n1 * n2), 3)}

res = {k: {"n": len(v["gc"]), "median_gc": round(st.median(v["gc"]), 4) if v["gc"] else None,
           "median_gc3": round(st.median(v["gc3"]), 4) if v["gc3"] else None} for k, v in vals.items()}
res["false_loss_vs_both_intact_gc"] = mwu(vals["false_loss"]["gc"], vals["both_intact"]["gc"])
res["false_loss_vs_both_intact_gc3"] = mwu(vals["false_loss"]["gc3"], vals["both_intact"]["gc3"])
json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res, indent=1))
