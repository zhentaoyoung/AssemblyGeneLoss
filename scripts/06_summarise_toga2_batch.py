"""Summarise the 68-species TOGA2 old-vs-new comparison and test what predicts false losses.

Usage: python 06_summarise_toga2_batch.py RAW_DIR DERIVED_DIR [MODE]
With MODE (matched|poorest, from 05b) reads toga2_batch_summary_<MODE>.tsv and writes *_<MODE> outputs.
Input : DERIVED_DIR/toga2_batch_summary.tsv (05), RAW_DIR/toga2/assemblies_and_species.tsv
Output: DERIVED_DIR/toga2_batch_stats.json, DERIVED_DIR/toga2_batch_table.tsv

Quality proxies of the OLD assembly (from TOGA2's ancestral placental gene set, ~15.7k genes):
  anc_inact = ancestral genes with inactivating mutations  (base-error proxy)
  anc_miss  = ancestral genes with missing sequence         (incompleteness proxy)
  contig N50
Outcome: fraction of old-assembly "lost" genes that are intact (FI/I) in the new assembly, and the
asymmetry of loss-like (L/UL) -> intact flips (old->new minus new->old).
Spearman rho with a two-sided permutation p-value (10,000 permutations, seed 1).
"""
import csv, json, math, os, random, statistics as st, sys

raw, der = sys.argv[1], sys.argv[2]
mode = sys.argv[3] if len(sys.argv) > 3 else ""
sfx = f"_{mode}" if mode else ""
R = list(csv.DictReader(open(os.path.join(der, f"toga2_batch_summary{sfx}.tsv"), encoding="utf-8"), delimiter="\t"))
T = {t["Assembly name"]: t for t in csv.DictReader(open(os.path.join(raw, "toga2", "assemblies_and_species.tsv"), encoding="utf-8"), delimiter="\t")}

def fl(x):
    try: return float(x)
    except Exception: return float("nan")
for r in R:
    o, n = T[r["old_assembly"]], T[r["new_assembly"]]
    na = lambda x: float("nan") if fl(x) < 0 else fl(x)   # TOGA2 uses -1 for "not computed"
    r["old_anc_inact"] = na(o["No. ancestral genes with inactivating mutations"]); r["old_anc_miss"] = na(o["No. ancestral genes with missing sequences"])
    r["new_anc_inact"] = na(n["No. ancestral genes with inactivating mutations"]); r["new_anc_miss"] = na(n["No. ancestral genes with missing sequences"])
    r["frac"] = fl(r["fraction_old_losses_intact_in_new"])
    r["asym"] = fl(r["losslike_old_intact_new"]) - fl(r["losslike_new_intact_old"])
    a_, b_ = fl(r["losslike_old_intact_new"]), fl(r["losslike_new_intact_old"])
    r["asym_norm"] = (a_ - b_) / (a_ + b_) if a_ + b_ else float("nan")
    r["log_old_n50"] = math.log10(fl(r["old_contig_n50"]))
    ORDERS = ("Chiroptera", "Rodentia", "Primates", "Artiodactyla", "Carnivora", "Lagomorpha", "Eulipotyphla", "Perissodactyla",
              "Sirenia", "Tubulidentata", "Proboscidea", "Pholidota", "Scandentia", "Afrosoricida", "Cingulata", "Pilosa")
    r["order"] = next((x.strip() for x in r["lineage"].split(";") if x.strip() in ORDERS), "other")

def rank(v):
    s = sorted(range(len(v)), key=lambda i: v[i]); out = [0.0] * len(v); i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and v[s[j + 1]] == v[s[i]]: j += 1
        for k in range(i, j + 1): out[s[k]] = (i + j) / 2
        i = j + 1
    return out
def pearson(a, b):
    ma, mb = st.mean(a), st.mean(b)
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
def spearman(x, y, nperm=10000):
    pairs = [(a, b) for a, b in zip(x, y) if not (math.isnan(a) or math.isnan(b))]
    a, b = rank([p[0] for p in pairs]), rank([p[1] for p in pairs]); rho = pearson(a, b)
    rnd = random.Random(1); bb = b[:]; hits = 0
    for _ in range(nperm):
        rnd.shuffle(bb); hits += abs(pearson(a, bb)) >= abs(rho) - 1e-12
    return {"rho": round(rho, 3), "p_perm": round((hits + 1) / (nperm + 1), 4), "n": len(pairs)}

f = lambda k: [r[k] for r in R]
fr = f("frac")
stats = {
    "n_species": len(R),
    "old_source": {s: sum(r["old_source"] == s for r in R) for s in set(f("old_source"))},
    "median_old_contig_n50": st.median(fl(x) for x in f("old_contig_n50")), "median_new_contig_n50": st.median(fl(x) for x in f("new_contig_n50")),
    "frac_old_lost_intact_new": {"median": st.median(fr), "q1": st.quantiles(fr, n=4)[0], "q3": st.quantiles(fr, n=4)[2], "min": min(fr), "max": max(fr)},
    "pooled_old_lost": sum(fl(x) for x in f("lost_old")), "pooled_old_lost_intact_new": sum(fl(x) for x in f("lost_old_intact_new")),
    "median_losslike_old_to_intact": st.median(fl(x) for x in f("losslike_old_intact_new")),
    "median_losslike_new_to_intact": st.median(fl(x) for x in f("losslike_new_intact_old")),
    "species_with_asym_positive": sum(r["asym"] > 0 for r in R),
    "median_multicopy_old_to_single": st.median(fl(x) for x in f("multicopy_old_single_new")),
    "median_multicopy_new_to_single": st.median(fl(x) for x in f("multicopy_new_single_old")),
    "species_more_multicopy_in_old": sum(fl(r["multicopy_old_single_new"]) > fl(r["multicopy_new_single_old"]) for r in R),
    "multicopy_definition": "single = one2one/many2one; zero-copy counted separately" if "multicopy_old_zero_new" in R[0] else "legacy: 'not multicopy' incl. zero copies",
    "median_multicopy_old_to_zero": st.median(fl(x) for x in f("multicopy_old_zero_new")) if "multicopy_old_zero_new" in R[0] else None,
    "median_multicopy_new_to_zero": st.median(fl(x) for x in f("multicopy_new_zero_old")) if "multicopy_old_zero_new" in R[0] else None,
    "median_asym_norm": st.median(f("asym_norm")), "species_with_asym_norm_positive": sum(r["asym_norm"] > 0 for r in R),
    "cor_asym_norm_vs_log_old_n50": spearman(f("asym_norm"), f("log_old_n50")),
    "cor_frac_vs_log_old_n50": spearman(fr, f("log_old_n50")),
    "cor_frac_vs_old_anc_inact": spearman(fr, f("old_anc_inact")),
    "cor_frac_vs_old_anc_miss": spearman(fr, f("old_anc_miss")),
    "cor_asym_vs_log_old_n50": spearman(f("asym"), f("log_old_n50")),
    "cor_asym_vs_old_anc_inact": spearman(f("asym"), f("old_anc_inact")),
    "cor_asym_vs_old_anc_miss": spearman(f("asym"), f("old_anc_miss")),
}
def subset_stats(rows, why):
    if not rows: return {"n": 0, "why": why}
    fr_ = [r["frac"] for r in rows]
    return {"n": len(rows), "why": why, "median_frac": round(st.median(fr_), 4),
            "pooled_frac": round(sum(fl(r["lost_old_intact_new"]) for r in rows) / sum(fl(r["lost_old"]) for r in rows), 4),
            "species_asym_positive": sum(r["asym"] > 0 for r in rows)}
# drop pairs whose NEW assembly has more ancestral genes with inactivating mutations than the old one
stats["sens_excl_new_worse_inact"] = subset_stats([r for r in R if not (fl(r["new_anc_inact"]) > fl(r["old_anc_inact"]))],
                                                  "new assembly has more TOGA2 inactivating mutations than old: excluded")
# drop pairs whose 'old' assembly was released after the 'new' one
if "old_after_new" in R[0]:
    stats["sens_excl_old_after_new"] = subset_stats([r for r in R if r["old_after_new"] not in ("True", True)], "old released after new: excluded")
    stats["n_old_after_new"] = sum(r["old_after_new"] in ("True", True) for r in R)
stats["pooled_fraction"] = round(stats["pooled_old_lost_intact_new"] / stats["pooled_old_lost"], 3)
by_order = {}
for r in R: by_order.setdefault(r["order"], []).append(r["frac"])
stats["median_frac_by_order"] = {k: (round(st.median(v), 3), len(v)) for k, v in sorted(by_order.items(), key=lambda kv: -len(kv[1]))}
json.dump(stats, open(os.path.join(der, f"toga2_batch_stats{sfx}.json"), "w"), indent=1)

cols = ["species", "order", "old_assembly", "old_source", "old_contig_n50", "old_anc_inact", "old_anc_miss", "new_assembly", "new_contig_n50",
        "new_anc_inact", "new_anc_miss", "lost_old", "lost_new", "lost_old_intact_new", "frac", "losslike_old_intact_new", "losslike_new_intact_old",
        "asym", "asym_norm", "multicopy_old_single_new", "multicopy_new_single_old"]
with open(os.path.join(der, f"toga2_batch_table{sfx}.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n"); w.writeheader()
    for r in sorted(R, key=lambda r: -r["frac"]): w.writerow(r)
print(json.dumps(stats, indent=1))
