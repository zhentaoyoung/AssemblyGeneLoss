"""Same-individual old/new assembly pairs: frameshift/stop disruption of a conserved human protein panel (miniprot).

Usage: python 15b_panel_pairs.py PANEL_DIR RAW_DIR
Input : PANEL_DIR/panel_summary.tsv and PANEL_DIR/panel_per_gene.tsv (hpc/panel_parse.py on Hoffman2),
        RAW_DIR/mammal_assembly_reports.jsonl (sequencing technology and assembler)
Output: PANEL_DIR/panel_pairs.tsv (one row per pair), printed as well.
Classes per protein (best hit): intact, disrupted (>= 80% covered with a frameshift or in-frame stop), partial, missing.
For pairs from the same individual, biology is identical, so every class change reflects the assemblies.
"""
import collections, csv, json, math, os, sys

pd, raw = sys.argv[1], sys.argv[2]
PAIRS = [("Peromyscus californicus", "GCA_007827085.1", "GCA_007827085.3", "same_biosample"),
         ("Tokudaia osimensis", "GCA_027943515.1", "GCA_060288135.1", "same_biosample"),
         ("Tupaia tana", "GCA_004365275.1", "GCA_026018925.2", "same_biosample"),
         ("Sotalia guianensis", "GCA_059578245.1", "GCA_060252115.1", "same_isolate_name"),
         ("Orcinus orca", "GCA_000331955.2", "GCA_937001465.1", "different_individuals")]
S = {r["assembly"]: r for r in csv.DictReader(open(os.path.join(pd, "panel_summary.tsv"), encoding="utf-8"), delimiter="\t")}
G = collections.defaultdict(dict)
for r in csv.DictReader(open(os.path.join(pd, "panel_per_gene.tsv"), encoding="utf-8"), delimiter="\t"):
    if r["gene"] == "POLM": continue   # appended for the orca check; real frameshifts in cetaceans
    G[r["assembly"]][r["gene"]] = r["class"]
meta = {}
for l in open(os.path.join(raw, "mammal_assembly_reports.jsonl"), encoding="utf-8"):
    r = json.loads(l); i = r["assembly_info"]; meta[r["accession"]] = (i.get("assembly_name", ""), i.get("sequencing_tech", ""), i.get("assembly_method", ""))
def sign_test(k, n):   # exact two-sided binomial test of k "introduced" among n discordant genes, p = 0.5
    if n == 0: return float("nan")
    pk = [math.comb(n, i) * 0.5 ** n for i in range(n + 1)]
    return min(1.0, sum(x for x in pk if x <= pk[k] * (1 + 1e-9)))
rows = []
for sp, o, n, ind in PAIRS:
    a, b = G[o], G[n]; g = set(a) & set(b)
    f = lambda x, y: sum(a[k] in x and b[k] in y for k in g)
    rows.append({"species": sp, "individual": ind, "old": o, "old_name": meta[o][0], "old_tech": meta[o][1], "new": n, "new_name": meta[n][0],
                 "new_tech": meta[n][1], "new_assembler": meta[n][2],
                 # fractions recomputed from per-gene classes so that POLM is really excluded
                 "old_frac_disrupted": round(sum(v == "disrupted" for v in a.values()) / len(a), 4),
                 "new_frac_disrupted": round(sum(v == "disrupted" for v in b.values()) / len(b), 4),
                 "old_frac_missing": round(sum(v == "missing" for v in a.values()) / len(a), 4),
                 "new_frac_missing": round(sum(v == "missing" for v in b.values()) / len(b), 4), "n_proteins": len(g),
                 "disrupted_to_intact": f({"disrupted"}, {"intact"}), "intact_to_disrupted": f({"intact"}, {"disrupted"}),
                 "missing_or_partial_to_intact": f({"missing", "partial"}, {"intact"}), "disrupted_both": f({"disrupted"}, {"disrupted"}),
                 "missing_or_partial_to_disrupted": f({"missing", "partial"}, {"disrupted"})})
    r = rows[-1]; dis = r["intact_to_disrupted"] + r["disrupted_to_intact"]
    # among genes intact-or-disrupted in BOTH assemblies: introduced vs fixed, exact sign test
    r["sign_test_p"] = float(f"{sign_test(r['intact_to_disrupted'], dis):.3g}")
    r["direction"] = "more errors in new" if r["intact_to_disrupted"] > r["disrupted_to_intact"] else ("fewer errors in new" if r["intact_to_disrupted"] < r["disrupted_to_intact"] else "equal")
with open(os.path.join(pd, "panel_pairs.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
for r in rows:
    print(f'{r["species"]} ({r["individual"]}): disrupted {r["old_frac_disrupted"]} -> {r["new_frac_disrupted"]}, missing {r["old_frac_missing"]} -> {r["new_frac_missing"]}; '
          f'fixed {r["disrupted_to_intact"]}, introduced {r["intact_to_disrupted"]}, rescued {r["missing_or_partial_to_intact"]}; {r["direction"]}, sign test p = {r["sign_test_p"]}')
