"""Group the 68-species TOGA2 comparison by the OLD assembly's sequencing/assembly technology.

Usage: python 09_false_loss_by_tech.py RAW_DIR DERIVED_DIR
Input : DERIVED_DIR/toga2_batch_table.tsv (06), DERIVED_DIR/toga2_batch_gc_summary.tsv (08),
        RAW_DIR/mammal_assembly_reports.jsonl (NCBI metadata), RAW_DIR/toga2/assemblies_and_species.tsv
Output: DERIVED_DIR/toga2_batch_by_tech.tsv (per species), DERIVED_DIR/toga2_batch_by_tech.json (group summaries)

Technology classes of the old assembly (from NCBI sequencing_tech + assembly_method):
  sanger       Sanger/capillary reads (incl. Sanger+Illumina hybrids)
  discovar     Illumina PCR-free + DISCOVAR de novo (Zoonomia/Broad 2017-2020)
  linked_10x   10x Genomics linked reads / Supernova
  illumina     other Illumina assemblers (ALLPATHS, SOAPdenovo, MaSuRCA, Platanus, ...)
  dnazoo       DNA Zoo Hi-C rescaffold of an earlier draft (contig technology varies)
Kruskal-Wallis across classes with n >= 3, p-value by 10,000 permutations (seed 1).
"""
import collections, csv, json, os, random, statistics as st, sys

raw, der = sys.argv[1], sys.argv[2]
B = {r["species"]: r for r in csv.DictReader(open(os.path.join(der, "toga2_batch_table.tsv"), encoding="utf-8"), delimiter="\t")}
G = {r["species"]: r for r in csv.DictReader(open(os.path.join(der, "toga2_batch_gc_summary.tsv"), encoding="utf-8"), delimiter="\t")}
T = {t["Assembly name"]: t for t in csv.DictReader(open(os.path.join(raw, "toga2", "assemblies_and_species.tsv"), encoding="utf-8"), delimiter="\t")}
meta = {}
for l in open(os.path.join(raw, "mammal_assembly_reports.jsonl"), encoding="utf-8"):
    r = json.loads(l); a = r["assembly_info"]
    meta[r["accession"]] = (a.get("sequencing_tech") or "", a.get("assembly_method") or "", a.get("release_date", ""), a.get("submitter", ""))
def num(acc): return acc.split("_")[1].split(".")[0] if acc and "_" in acc else ""
by_num = {}
for acc, m in meta.items(): by_num.setdefault(num(acc), m)

def classify(tech, method):
    t = (tech + " " + method).lower()
    if any(k in t for k in ("sanger", "abi 3730", "abi3730", "capillary")): return "sanger"
    if "discovar" in t: return "discovar"
    if any(k in t for k in ("10x", "chromium", "supernova")): return "linked_10x"
    if any(k in t for k in ("illumina", "hiseq", "novaseq", "allpaths", "soapdenovo", "masurca", "platanus", "abyss", "meraculous", "bgi")): return "illumina"
    return "unknown"

rows = []
for sp, b in B.items():
    o = T[b["old_assembly"]]
    if o["Source of assembly"].startswith("DNA Zoo"):
        cls, tech, method, date, sub = "dnazoo", "", "", o["Assembly submission date"], "DNA Zoo"
    else:
        acc = o["NCBI accession"]; m = meta.get(acc) or by_num.get(num(acc)) or ("", "", "", "")
        tech, method, date, sub = m; cls = classify(tech, method)
    rows.append({"species": sp, "old_assembly": b["old_assembly"], "tech_class": cls, "seq_tech": tech, "assembly_method": method,
                 "release_date": date, "submitter": sub, "old_contig_n50": b["old_contig_n50"], "frac": float(b["frac"]),
                 "asym": float(b["asym"]), "auc_gc3": float(G[sp]["auc_gc3"])})

def kw(groups, nperm=10000):
    data = [(v, g) for g, vs in groups.items() for v in vs]
    def H(lbl):
        # average ranks for ties, so H is the standard Kruskal-Wallis statistic
        allv = sorted(range(len(data)), key=lambda i: data[i][0]); rk = [0.0] * len(data); k = 0
        while k < len(allv):
            j = k
            while j + 1 < len(allv) and data[allv[j + 1]][0] == data[allv[k]][0]: j += 1
            for m in range(k, j + 1): rk[allv[m]] = (k + j) / 2 + 1
            k = j + 1
        n = len(data); s = collections.defaultdict(list)
        for i, g in enumerate(lbl): s[g].append(rk[i])
        return 12 / (n * (n + 1)) * sum(len(v) * (st.mean(v) - (n + 1) / 2) ** 2 for v in s.values())
    lbl = [g for _, g in data]; h0 = H(lbl); rnd = random.Random(1); hits = 0
    for _ in range(nperm):
        p = lbl[:]; rnd.shuffle(p); hits += H(p) >= h0 - 1e-12
    return {"H": round(h0, 2), "p_perm": round((hits + 1) / (nperm + 1), 4)}

summ = {"n": len(rows), "groups": {}}
for k in ("frac", "auc_gc3", "asym"):
    grp = collections.defaultdict(list)
    for r in rows: grp[r["tech_class"]].append(r[k])
    summ["groups"][k] = {g: {"n": len(v), "median": round(st.median(v), 3)} for g, v in sorted(grp.items())}
    summ["kruskal_" + k] = kw({g: v for g, v in grp.items() if len(v) >= 3})
json.dump(summ, open(os.path.join(der, "toga2_batch_by_tech.json"), "w"), indent=1)
with open(os.path.join(der, "toga2_batch_by_tech.tsv"), "w", encoding="utf-8", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader()
    for r in sorted(rows, key=lambda r: (r["tech_class"], -r["frac"])): w.writerow(r)
print(json.dumps(summ, indent=1))
