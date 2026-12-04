"""Compare retrocopy-like loci of the same parent genes between old and new assemblies, by identity to the parent.

Usage: python 18b_retro_compare.py RETRO_SUMMARY_TSV OUT_TSV
Input : retro_summary.tsv from hpc/retro_parse.py (species, assembly old/new, gene, n_retro_98, n_retro_95_98,
        n_retro_80_95, n_multiexon_hits)
Output: OUT_TSV with per-species totals per identity bin (old, new, new-old) and the number of genes with more
        copies in old vs new per bin; printed table.
Identity bins approximate copy age: >= 98% (very recent), 95-98% (recent), 80-95% (older).
"""
import collections, csv, sys

src, out = sys.argv[1], sys.argv[2]
D = collections.defaultdict(lambda: collections.defaultdict(dict))
for r in csv.DictReader(open(src, encoding="utf-8"), delimiter="\t"):
    D[r["species"]][r["gene"]][r["assembly"]] = r
bins = [("n_retro_98", ">=98%"), ("n_retro_95_98", "95-98%"), ("n_retro_80_95", "80-95%")]
rows = []
for sp, genes in sorted(D.items()):
    for col, lab in bins:
        o = sum(int(g.get("old", {}).get(col, 0)) for g in genes.values()); n = sum(int(g.get("new", {}).get(col, 0)) for g in genes.values())
        mo = sum(int(g.get("old", {}).get(col, 0)) > int(g.get("new", {}).get(col, 0)) for g in genes.values())
        mn = sum(int(g.get("new", {}).get(col, 0)) > int(g.get("old", {}).get(col, 0)) for g in genes.values())
        rows.append({"species": sp, "identity_bin": lab, "old_loci": o, "new_loci": n, "new_minus_old": n - o,
                     "genes_more_in_old": mo, "genes_more_in_new": mn, "n_genes": len(genes)})
with open(out, "w", encoding="utf-8", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
print("species\tbin\told\tnew\tgenes_more_old\tgenes_more_new")
for r in rows: print(f'{r["species"]}\t{r["identity_bin"]}\t{r["old_loci"]}\t{r["new_loci"]}\t{r["genes_more_in_old"]}\t{r["genes_more_in_new"]}')
