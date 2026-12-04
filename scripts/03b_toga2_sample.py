"""Define the TOGA2 old/new sample and choose the old/new assembly per species (replaces the 68-species rule of 03/05).

Usage: python 03b_toga2_sample.py RAW_DIR DERIVED_DIR OUT_DIR
Inputs : RAW_DIR/toga2/assemblies_and_species.tsv (TOGA2 release list), DERIVED_DIR/assembly_pairs.tsv (02),
         RAW_DIR/toga2/hg38_dirs.txt (directories with an hg38-reference TOGA2 run)
Output : OUT_DIR/toga2_sample.tsv  one row per species, with a "matched" and a "poorest" old assembly.

Rules:
- Sample: every TOGA2 mammal species (first two words of Species) with at least one assembly of contig N50 < 100 kb
  ("old") and one >= 1 Mb ("new") that has an hg38 TOGA2 run. Hybrids (" x ") and "sp." names are excluded.
- matched old (primary): the NCBI pair-table old assembly if TOGA2 has it (exact accession, else same GCA/GCF number,
  preferring the same version), else the annotated alternative old of the pair table, else the earliest-submitted
  TOGA2 old assembly (ties: lower N50). Intended to be the assembly published studies most likely used.
- poorest old (sensitivity): the TOGA2 old assembly with the lowest contig N50 (the previous rule of 05).
- new: the TOGA2 new assembly with the highest contig N50 among those with the same Species string (subspecies) as the
  old assembly, if any; otherwise the highest overall. subspecies_match records whether the full Species strings agree.
NCBI pair-table assemblies are matched to TOGA2 by accession only (same number; same prefix and closest version
preferred); TOGA2 species names are used as given (no synonym table, so e.g. Sorex fumeus labelled S. cinereus is missed).
Old assemblies shared by two species are counted once (see EXCLUDE); old_after_new flags pairs whose old assembly
was released after the new one.
"""
import collections, csv, os, sys

raw, der, out = sys.argv[1:4]; os.makedirs(out, exist_ok=True)
T = [t for t in csv.DictReader(open(os.path.join(raw, "toga2", "assemblies_and_species.tsv"), encoding="utf-8"), delimiter="\t")
     if t["Taxonomic Lineage"].startswith("Mammalia")]
hg38 = set(open(os.path.join(raw, "toga2", "hg38_dirs.txt")).read().split())
def n50(t):
    try: return int(t["contig N50 (bp)"])
    except Exception: return -1
def num(a): return a.split("_")[1].split(".")[0] if a and a.startswith(("GCA_", "GCF_")) else ""
def ver(a): return int(a.split(".")[1]) if a and "." in a else 0
def binom(s): return " ".join(s.split()[:2])

by_sp = collections.defaultdict(list); by_num = collections.defaultdict(list)
for t in T:
    if " x " in t["Species"] or " sp." in t["Species"] or t["Directory Name"] not in hg38: continue
    by_sp[binom(t["Species"])].append(t)
    if num(t["NCBI accession"]): by_num[num(t["NCBI accession"])].append(t)

def find_acc(acc):
    """TOGA2 assembly for an NCBI accession: exact accession, else same number with the closest version."""
    c = by_num.get(num(acc), [])
    if not c: return None, ""
    exact = [t for t in c if t["NCBI accession"] == acc]
    if exact: return exact[0], "exact"
    # prefer the same prefix (GCA vs GCF), then the closest version
    return min(c, key=lambda t: (t["NCBI accession"][:3] != acc[:3], abs(ver(t["NCBI accession"]) - ver(acc)))), "same_number"

P = list(csv.DictReader(open(os.path.join(der, "assembly_pairs.tsv"), encoding="utf-8"), delimiter="\t"))
pair_old = {}   # TOGA2 species -> (TOGA2 assembly, how matched, pair-table species)
for p in P:
    for acc in (p["accession_old"], p["annotated_old_alt_accession"]):
        if not acc: continue
        t, how = find_acc(acc)
        if t and n50(t) < 100_000:
            pair_old.setdefault(binom(t["Species"]), (t, how + ("" if acc == p["accession_old"] else "_annotated_alt"), p["species"]))
            break

rows = []; drop = collections.Counter()
T_by = {t["Directory Name"]: t for t in T}
for sp, ts in sorted(by_sp.items()):
    olds = [t for t in ts if 0 <= n50(t) < 100_000]; news = [t for t in ts if n50(t) >= 1_000_000]
    if not olds or not news: continue
    if sp in pair_old: m_old, m_how, p_sp = pair_old[sp]
    else:
        m_old = min(olds, key=lambda t: (t["Assembly submission date"] or "9999", n50(t))); m_how, p_sp = "earliest_toga2", ""
    p_old = min(olds, key=n50)
    def pick_new(old):
        same = [t for t in news if t["Species"] == old["Species"]]
        return max(same or news, key=n50), bool(same)
    m_new, m_ss = pick_new(m_old); p_new, p_ss = pick_new(p_old)
    r = {"species": sp, "pair_table_species": p_sp, "matched_how": m_how, "n_toga2_old": len(olds), "n_toga2_new": len(news)}
    for tag, o, n, ss in (("matched", m_old, m_new, m_ss), ("poorest", p_old, p_new, p_ss)):
        r.update({f"{tag}_old_assembly": o["Assembly name"], f"{tag}_old_dir": o["Directory Name"], f"{tag}_old_accession": o["NCBI accession"],
                  f"{tag}_old_species": o["Species"], f"{tag}_old_contig_n50": n50(o), f"{tag}_old_date": o["Assembly submission date"],
                  f"{tag}_old_source": o["Source of assembly"],
                  f"{tag}_new_assembly": n["Assembly name"], f"{tag}_new_dir": n["Directory Name"], f"{tag}_new_species": n["Species"],
                  f"{tag}_new_contig_n50": n50(n), f"{tag}_new_date": n["Assembly submission date"], f"{tag}_subspecies_match": ss,
               # the "old" (low-N50) assembly was released after the "new" one: it cannot be the assembly older papers used
               f"{tag}_old_after_new": (o["Assembly submission date"] or "") > (n["Assembly submission date"] or "")})
    rows.append(r)
# The same old assembly listed under two species (identical contig and scaffold N50) is counted once: keep the
# species whose name it was first submitted under, i.e. drop later splits.
# Known case: Balaenoptera ricei (split from B. edeni in 2021) shares the DNA Zoo old assembly of B. edeni.
EXCLUDE = {"Balaenoptera ricei": "shares its old assembly (identical N50s) with Balaenoptera edeni"}
sig = collections.Counter((T_by[r["matched_old_dir"]]["contig N50 (bp)"], T_by[r["matched_old_dir"]]["scaffold N50 (bp)"]) for r in rows)
dups = [r["species"] for r in rows if sig[(T_by[r["matched_old_dir"]]["contig N50 (bp)"], T_by[r["matched_old_dir"]]["scaffold N50 (bp)"])] > 1]
print("old assemblies shared between species:", dups)
excluded = [r for r in rows if r["species"] in EXCLUDE]
rows = [r for r in rows if r["species"] not in EXCLUDE]
for r in excluded: print("excluded:", r["species"], "-", EXCLUDE[r["species"]])
with open(os.path.join(out, "toga2_sample.tsv"), "w", encoding="utf-8", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
C = collections.Counter
print("species in sample:", len(rows))
print("matched_how:", dict(C(r["matched_how"] for r in rows)))
print("matched old differs from poorest old:", sum(r["matched_old_assembly"] != r["poorest_old_assembly"] for r in rows))
print("subspecies match (matched pair):", dict(C(r["matched_subspecies_match"] for r in rows)))
print("old released after new (matched):", sum(r["matched_old_after_new"] for r in rows))
prev = os.path.join(der, "toga2_batch_summary.tsv")   # optional: overlap with the earlier 68-species batch (v1 only)
if os.path.exists(prev):
    print("in previous 68:", sum(r["species"] in {x["species"] for x in csv.DictReader(open(prev, encoding="utf-8"), delimiter="\t")} for r in rows))
