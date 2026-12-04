"""Match the assembly pair table against the TOGA2 data release (genome.senckenberg.de/download/TOGA2/).

Usage: python 03_match_toga2.py RAW_DIR DERIVED_DIR
Input : RAW_DIR/toga2/assemblies_and_species.tsv   (TOGA2 release list, downloaded 2026-12-01)
        DERIVED_DIR/assembly_pairs.tsv               (from 02_select_pairs.py)
Output: DERIVED_DIR/toga2_pairs.tsv                  one row per pair species with TOGA2 old/new assemblies
        DERIVED_DIR/toga2_match_summary.json

For each pair species, every TOGA2 mammal assembly of that species is classed old (contig N50 < 100 kb)
or new (>= 1 Mb). A "TOGA2-ready" species has at least one old and one new TOGA2 assembly, so gene-loss
and duplication calls can be compared without running TOGA ourselves. We also report whether our chosen
old/new accession itself is in TOGA2 (exact accession, or same GCA/GCF number with another version/prefix).
"""
import collections, csv, json, os, sys

raw, der = sys.argv[1], sys.argv[2]
T = list(csv.DictReader(open(os.path.join(raw, "toga2", "assemblies_and_species.tsv"), encoding="utf-8"), delimiter="\t"))
P = list(csv.DictReader(open(os.path.join(der, "assembly_pairs.tsv"), encoding="utf-8"), delimiter="\t"))

def num(acc): return acc.split("_")[1].split(".")[0] if acc and "_" in acc else ""
def i(x):
    try: return int(x)
    except Exception: return -1

mam = [t for t in T if t["Taxonomic Lineage"].startswith("Mammalia")]
by_sp, by_acc, by_num = collections.defaultdict(list), {}, collections.defaultdict(list)
for t in mam:
    sp = " ".join(t["Species"].split()[:2])
    by_sp[sp].append(t)
    a = t["NCBI accession"]
    if a and a != "NULL":
        by_acc[a] = t; by_num[num(a)].append(t)

def find(acc):
    if acc in by_acc: return "exact", by_acc[acc]
    if num(acc) in by_num: return "same_number", by_num[num(acc)][0]
    return "", None

def desc(t):
    return f'{t["Assembly name"]}|{t["NCBI accession"]}|{t["contig N50 (bp)"]}'

rows = []
for p in P:
    sp = p["species"]
    ts = by_sp.get(sp, [])
    old_t = sorted([t for t in ts if 0 <= i(t["contig N50 (bp)"]) < 100_000], key=lambda t: i(t["contig N50 (bp)"]))
    new_t = sorted([t for t in ts if i(t["contig N50 (bp)"]) >= 1_000_000], key=lambda t: -i(t["contig N50 (bp)"]))
    r = {"species": sp, "n_toga2_assemblies": len(ts), "toga2_ready": bool(old_t and new_t),
         "n_toga2_old": len(old_t), "n_toga2_new": len(new_t),
         "toga2_old_best_match": "", "toga2_new_best": desc(new_t[0]) if new_t else "",
         "toga2_old_all": ";".join(desc(t) for t in old_t), "toga2_new_all": ";".join(desc(t) for t in new_t)}
    for tag in ("old", "new"):
        how, t = find(p[f"accession_{tag}"])
        r[f"our_{tag}_in_toga2"] = how
        r[f"our_{tag}_toga2_name"] = t["Assembly name"] if t else ""
        r[f"our_{tag}_toga2_dir"] = t["Directory Name"] if t else ""
    for alt in ("annotated_old_alt_accession", "annotated_new_alt_accession"):
        how, t = find(p[alt]) if p[alt] else ("", None)
        r[alt.replace("_accession", "_in_toga2")] = how
    # TOGA2 old assembly to use: our chosen old if present, else the TOGA2 old assembly released earliest-looking (lowest N50 kept as tiebreak)
    if r["our_old_in_toga2"]:
        r["toga2_old_best_match"] = r["our_old_toga2_name"]
    elif old_t:
        r["toga2_old_best_match"] = desc(min(old_t, key=lambda t: (t["Assembly submission date"] or "9999", i(t["contig N50 (bp)"]))))
    for k in ("accession_old", "assembly_name_old", "contig_n50_old", "accession_new", "assembly_name_new", "contig_n50_new", "same_individual"):
        r[k] = p[k]
    # ancestral-gene quality metrics from TOGA2 (missing / inactivated ancestral genes) for the matched assemblies
    for tag in ("old", "new"):
        _, t = find(p[f"accession_{tag}"])
        r[f"toga2_{tag}_anc_intact"] = t["No. ancestral genes with intact ORF"] if t else ""
        r[f"toga2_{tag}_anc_inactivating"] = t["No. ancestral genes with inactivating mutations"] if t else ""
        r[f"toga2_{tag}_anc_missing"] = t["No. ancestral genes with missing sequences"] if t else ""
    rows.append(r)

with open(os.path.join(der, "toga2_pairs.tsv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)

C = collections.Counter
both_ours = [r for r in rows if r["our_old_in_toga2"] and r["our_new_in_toga2"]]
summ = {
    "toga2_assemblies_total": len(T), "toga2_mammal_assemblies": len(mam), "toga2_mammal_species": len(by_sp),
    "pair_species": len(rows), "pair_species_in_toga2": sum(r["n_toga2_assemblies"] > 0 for r in rows),
    "toga2_ready_species": sum(r["toga2_ready"] for r in rows),
    "our_old_in_toga2": dict(C(r["our_old_in_toga2"] or "no" for r in rows)),
    "our_new_in_toga2": dict(C(r["our_new_in_toga2"] or "no" for r in rows)),
    "both_our_assemblies_in_toga2": len(both_ours),
    "both_ours_same_individual": dict(C(r["same_individual"] for r in both_ours)),
    "toga2_ready_species_list": sorted(r["species"] for r in rows if r["toga2_ready"]),
}
json.dump(summ, open(os.path.join(der, "toga2_match_summary.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print(json.dumps({k: v for k, v in summ.items() if k != "toga2_ready_species_list"}, indent=1))
print(len(summ["toga2_ready_species_list"]), summ["toga2_ready_species_list"])
