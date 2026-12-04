"""Gene-level check of the panel result: are TOGA2's false losses the same genes that miniprot
finds disrupted or split in the old assembly?

Usage: python 21_panel_gene_level.py DERIVED_DIR
Inputs : DERIVED_DIR/toga2_batch_table_matched.tsv, DERIVED_DIR/toga2_batch_matched/<species>.genes.tsv (04),
         DERIVED_DIR/panel83_per_gene.tsv (miniprot, 1,487 conserved human proteins; matched by gene symbol)
Output : DERIVED_DIR/panel_gene_level.tsv (per species 2x3 counts) and a printed summary.
Genes: panel genes whose symbol is unique in the TOGA2 gene table and that are intact (FI/I) in the new assembly.
Outcome: TOGA2 calls the gene lost (L) in the old assembly (= false loss) vs intact (FI/I) in the old assembly.
Panel class in the OLD assembly: intact, disrupted (frameshift/stop, cov >= 80%), short (hit < 50% cov), other
(no hit or partial 50-80%). Pooled odds ratios are Mantel-Haenszel across species.
"""
import collections, csv, os, sys
der = sys.argv[1]
B = list(csv.DictReader(open(os.path.join(der, "toga2_batch_table_matched.tsv"), encoding="utf-8"), delimiter="\t"))
P = collections.defaultdict(dict)
# optional gap split: DERIVED_DIR/panel83_dis_gapclass.tsv from script 23 marks each disrupted
# call as gap-caused (all its frameshift/stop segments within 10 bp of a run of >= 10 N) or gap-free
gf = os.path.join(der, "panel83_dis_gapclass.tsv")
GAP = {(r["assembly"], r["gene"]): int(r["gap_caused"]) for r in csv.DictReader(open(gf, encoding="utf-8"), delimiter="\t")} if os.path.exists(gf) else None
K = ("intact", "disrupted_nogap", "disrupted_gap", "short", "other") if GAP is not None else ("intact", "disrupted", "short", "other")
for r in csv.DictReader(open(os.path.join(der, "panel83_per_gene.tsv"), encoding="utf-8"), delimiter="\t"):
    c = r["class"]
    if c == "missing": c = "short" if float(r["coverage"]) > 0 else "other"
    elif c == "partial": c = "other"
    elif c == "disrupted" and GAP is not None: c = "disrupted_gap" if GAP.get((r["assembly"], r["gene"]), 0) else "disrupted_nogap"
    P[r["assembly"]][r["gene"]] = c
rows = []; tot = collections.Counter()
for b in B:
    pa = P.get(b["old_assembly"])
    if not pa: continue
    G = list(csv.DictReader(open(os.path.join(der, "toga2_batch_matched", b["species"].replace(" ", "_") + ".genes.tsv"), encoding="utf-8"), delimiter="\t"))
    nsym = collections.Counter(g["symbol"] for g in G)
    n = collections.Counter()
    for g in G:
        if nsym[g["symbol"]] != 1 or g["symbol"] not in pa or g["status_new"] not in ("FI", "I"): continue
        y = "lost" if g["status_old"] == "L" else "intact" if g["status_old"] in ("FI", "I") else None
        if y: n[(pa[g["symbol"]], y)] += 1
    rows.append({"species": b["species"], **{f"{k}_{y}": n[(k, y)] for k in K for y in ("lost", "intact")}})
    tot.update(n)
with open(os.path.join(der, "panel_gene_level.tsv"), "w", encoding="utf-8", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
print("species", len(rows))
for k in K:
    l, i = tot[(k, "lost")], tot[(k, "intact")]
    print(f"panel {k:9s} in old: TOGA2 lost {l:6d}, intact {i:7d}, share lost {l/(l+i):.4f}")
def mh(k):
    num = den = 0; pos = neg = 0
    for r in rows:
        a, b_, c, d = r[f"{k}_lost"], r[f"{k}_intact"], r["intact_lost"], r["intact_intact"]; t = a + b_ + c + d
        if t: num += a * d / t; den += b_ * c / t
        if a + b_ and c + d:
            pk, p0 = a / (a + b_), c / (c + d); pos += pk > p0; neg += pk < p0
    return num / den, pos, neg
for k in K[1:]:
    o, pos, neg = mh(k); print(f"MH odds ratio TOGA2 false loss, panel {k} vs panel intact: {o:.1f}; species higher {pos}, lower {neg}")
# share of TOGA2 false losses explained by a panel defect in the old assembly
fl = sum(tot[(k, "lost")] for k in K)
print(f"TOGA2 false losses among panel genes: {fl}; by panel class in old: " + ", ".join(f"{k} {tot[(k, 'lost')]/fl:.3f}" for k in K))
# summary table for the manuscript; "intact" here is the
# panel class called "complete" in the manuscript; a combined "disrupted" row is added when the gap split is in use
summ = []
classes = list(K) + (["disrupted"] if "disrupted_nogap" in K else [])
for k in classes:
    if k == "disrupted" and "disrupted_nogap" in K:
        for r in rows: r["disrupted_lost"] = r["disrupted_nogap_lost"] + r["disrupted_gap_lost"]; r["disrupted_intact"] = r["disrupted_nogap_intact"] + r["disrupted_gap_intact"]
    l = sum(r[f"{k}_lost"] for r in rows); i = sum(r[f"{k}_intact"] for r in rows)
    o, pos, neg = mh(k) if k != "intact" else (1.0, 0, 0)
    summ.append({"panel_class_in_fragmented": {"intact": "complete", "short": "truncated", "other": "partial_or_absent", "disrupted_gap": "disrupted_gap_associated", "disrupted_nogap": "disrupted_not_gap_associated"}.get(k, k), "toga2_lost": l, "toga2_intact": i, "share_lost": round(l / (l + i), 4),
                 "mh_odds_ratio_vs_complete": round(o, 2), "species_higher": pos, "species_lower": neg,
                 "share_of_all_false_losses": round(l / fl, 4) if k != "disrupted" or "disrupted_nogap" not in K else round(l / fl, 4)})
with open(os.path.join(der, "panel_gene_level_summary.tsv"), "w", encoding="utf-8", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(summ[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(summ)
