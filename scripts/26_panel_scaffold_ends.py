"""Do truncated panel alignments sit at scaffold ends?

Usage: python 26_panel_scaffold_ends.py DERIVED_V2
Inputs : DERIVED_V2/panel83_per_gene.tsv (class, coverage), DERIVED_V2/panel83_gaps.tsv (hpc/panel_gaps.py, with seq_len
         and dist_end = distance from the aligned span to the nearer end of the sequence carrying it),
         DERIVED_V2/panel_old_new.tsv (the 82 species' fragmented and contiguous assemblies)
Output : DERIVED_V2/panel_scaffold_ends.tsv (one row per assembly side and class: n, share within 1 kb / 5 kb / 20 kb of a
         scaffold end, median scaffold length) and a printed summary.
Classes: truncated = 'missing' with an alignment (coverage > 0, i.e. < 50% of the protein aligned); intact; disrupted.
A truncated alignment within a few kb of a scaffold end is consistent with a gene broken by that end; one far from any
end points to a partly unassembled (gap) or divergent gene instead.
"""
import collections, csv, os, statistics as st, sys
der = sys.argv[1]
rd = lambda f: csv.DictReader(open(os.path.join(der, f), encoding="utf-8"), delimiter="\t")
G = {(r["assembly"], r["gene"]): (int(r["seq_len"]), int(r["dist_end"])) for r in rd("panel83_gaps.tsv")}
P = list(rd("panel_old_new.tsv"))
side = {}
for p in P: side[p["old_assembly"]] = "fragmented"; side[p["new_assembly"]] = "contiguous"
D = collections.defaultdict(list); per_asm = collections.defaultdict(lambda: collections.Counter())
for r in rd("panel83_per_gene.tsv"):
    a = r["assembly"]
    if a not in side or (a, r["gene"]) not in G: continue
    c = r["class"]
    if c == "missing": c = "truncated" if float(r["coverage"]) > 0 else None
    if c not in ("truncated", "intact", "disrupted"): continue
    L, d = G[(a, r["gene"])]
    D[(side[a], c)].append((d, L))
    if c == "truncated" and side[a] == "fragmented":
        per_asm[a]["n"] += 1; per_asm[a]["end5k"] += d <= 5000
rows = []
for (sd, c), v in sorted(D.items()):
    n = len(v); f = lambda k: sum(d <= k for d, _ in v) / n
    rows.append({"assemblies": sd, "class": c, "n": n, "within_1kb": round(f(1000), 4), "within_5kb": round(f(5000), 4),
                 "within_20kb": round(f(20000), 4), "median_scaffold_len": int(st.median(L for _, L in v))})
with open(os.path.join(der, "panel_scaffold_ends.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
for r in rows: print(r)
# same comparison within scaffold-length strata, so that the intact baseline is matched for scaffold length
strata = [(0, 50_000, "<50 kb"), (50_000, 200_000, "50-200 kb"), (200_000, float("inf"), ">=200 kb")]
srows = []
for c in ("truncated", "intact"):
    v = D[("fragmented", c)]
    for lo, hi, lab in strata:
        w = [d for d, L in v if lo <= L < hi]
        if w: srows.append({"class": c, "scaffold_length": lab, "n": len(w), "within_5kb": round(sum(d <= 5000 for d in w) / len(w), 4)})
with open(os.path.join(der, "panel_scaffold_ends_by_length.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    w = csv.DictWriter(fh, fieldnames=list(srows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(srows)
for r in srows: print(r)
with open(os.path.join(der, "panel_scaffold_ends_by_assembly.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("assembly\ttruncated_alignments\tshare_within_5kb_of_end\n")
    for a, c in sorted(per_asm.items()): fh.write(f"{a}\t{c['n']}\t{c['end5k'] / c['n']:.4f}\n")
sh = [c["end5k"] / c["n"] for c in per_asm.values() if c["n"] >= 5]
print(f"fragmented assemblies with >= 5 truncated alignments: {len(sh)}; share within 5 kb of an end: median {st.median(sh):.2f}, range {min(sh):.2f}-{max(sh):.2f}")
