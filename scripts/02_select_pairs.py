"""Pick one old/poor and one new/good assembly per mammal species.

Usage: python 02_select_pairs.py RAW_DIR DERIVED_DIR
Input : RAW_DIR/mammal_assembly_reports.jsonl   (from 01_scan_ncbi_assembly_pairs.py)
Output: DERIVED_DIR/assembly_pairs.tsv          one row per species with a pair
        DERIVED_DIR/assembly_units.tsv          every deduplicated assembly unit (audit trail)
        DERIVED_DIR/assembly_pairs_summary.json counts used in docs/assembly_pairs_summary.md

Rules (see docs/assembly_pairs_summary.md for the rationale):
1. GenBank (GCA) records only; RefSeq (GCF) records are used only to look up RefSeq annotation.
   All versions of a GCA accession are kept: a later version can be a full re-assembly
   (e.g. Microcebus murinus GCA_000165445.1 -> .3), and older papers used the earlier version.
2. Drop alternate pseudohaplotypes, hybrids (" x " in name), unnamed species ("sp."),
   and atypical assemblies flagged partial or unverified source organism. Other NCBI atypical flags
   (contaminated, genome length too small/large) are kept and reported in the atypical_* columns.
3. Species = first two words of organism_name; a third word (or BioSample sub_species) is the subspecies.
4. Duplicate submissions from one project are collapsed: assemblies with the same BioProject,
   the same individual (BioSample, else isolate name) and the same contig-N50 class
   (old < 100 kb, mid, new >= 1 Mb) form one unit. An old unit is represented by its earliest submission,
   other units by the current version with the best contig N50.
   This merges hap1/hap2, maternal/paternal and principal copies without merging a genuine re-assembly.
5. Old = earliest-released unit with contig N50 < 100 kb (ties: lower N50). If it has no RefSeq annotation
   but another old unit does, that one is reported as annotated_old_alt_* (likely what annotation-based papers used).
   Likewise annotated_new_alt_* gives the best RefSeq-annotated >= 1 Mb assembly when the chosen new one is unannotated.
   New = unit with highest contig N50 >= 1 Mb (ties: later release). Pairs need old and new from different units.
   The worst (lowest-N50) old unit is also reported when it differs from the chosen old one.
"""
import collections, csv, json, os, re, statistics as st, sys

raw, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
OLD_MAX, NEW_MIN = 100_000, 1_000_000
BAD_ATYPICAL = {"partial", "unverified source organism"}
NA = {"", "not applicable", "not collected", "missing", "na", "n/a", "unknown", "none", "not provided"}

recs = [json.loads(l) for l in open(os.path.join(raw, "mammal_assembly_reports.jsonl"), encoding="utf-8")]

def num(acc): return acc.split("_")[1].split(".")[0]
def ver(acc): return int(acc.split(".")[1])

# RefSeq annotation lookup: each GCF record names the exact GCA version it copies (paired_assembly)
refseq = {}
for r in recs:
    if not r["accession"].startswith("GCF_"): continue
    k = r["assembly_info"].get("paired_assembly", {}).get("accession")
    if not k: continue
    a = r.get("annotation_info", {})
    refseq[k] = {"accession": r["accession"], "annot": a.get("name", ""), "annot_date": a.get("release_date", ""),
                 "status": r["assembly_info"].get("assembly_status", ""), "category": r["assembly_info"].get("refseq_category", "")}

# every version of each GCA accession
latest = {r["accession"]: r for r in recs if r["accession"].startswith("GCA_")}

def tech_class(t):
    t = (t or "").lower()
    lr = re.search(r"pacbio|pac bio|nanopore|\bont\b|ont-|hifi|revio|sequel|promethion|minion|gridion|\bccs\b|\bclr\b|rs ?ii|onso", t)
    sr = re.search(r"illumina|hiseq|hi-seq|novaseq|nextseq|miseq|bgi|mgi|dnbseq|454|solid|10x|chromium|x ten|hiseqx|genome analyzer", t)
    sg = re.search(r"sanger|abi ?3730|abi ?3700|capillary", t)
    parts = [n for n, m in (("long", lr), ("short", sr), ("sanger", sg)) if m]
    if not parts: return "unknown"
    if "long" in parts: return "long" if len(parts) == 1 else "long+" + "+".join(p for p in parts if p != "long")
    return "+".join(parts)

def clean(v):
    v = (v or "").strip()
    return "" if v.lower() in NA else v

drop = collections.Counter()
rows = []
for r in latest.values():
    o, a, s = r["organism"], r["assembly_info"], r["assembly_stats"]
    name = o["organism_name"]
    if " x " in name: drop["hybrid"] += 1; continue
    w = name.split()
    if len(w) < 2 or w[1] in ("sp.", "cf.", "aff.") : drop["unnamed_species"] += 1; continue
    if a.get("assembly_type") == "alternate-pseudohaplotype" or a.get("diploid_role") == "alternate_pseudohaplotype_of_diploid":
        drop["alternate_haplotype"] += 1; continue
    warn = set((a.get("atypical") or {}).get("warnings", []))
    if warn & BAD_ATYPICAL: drop["atypical_" + "/".join(sorted(warn & BAD_ATYPICAL))] += 1; continue
    bs = a.get("biosample", {})
    n50 = int(s.get("contig_n50") or 0)
    rs = refseq.get(r["accession"], {})
    pa = a.get("paired_assembly", {})
    subsp = " ".join(w[2:]) if len(w) > 2 else clean(bs.get("sub_species", ""))
    rows.append({
        "species": " ".join(w[:2]), "organism_name": name, "tax_id": o.get("tax_id"), "subspecies": subsp,
        "breed": clean(bs.get("breed", "") or o.get("infraspecific_names", {}).get("breed", "")),
        "accession": r["accession"], "assembly_name": a.get("assembly_name", ""), "release_date": a.get("release_date", ""),
        "assembly_status": a.get("assembly_status", ""), "assembly_level": a.get("assembly_level", ""),
        "diploid_role": a.get("diploid_role", ""), "atypical": ";".join(sorted(warn)),
        "contig_n50": n50, "scaffold_n50": int(s.get("scaffold_n50") or 0), "total_length": int(s.get("total_sequence_length") or 0),
        "n_contigs": int(s.get("number_of_contigs") or 0),
        "seq_tech": (a.get("sequencing_tech") or "").replace("\t", " "), "tech_class": tech_class(a.get("sequencing_tech")),
        "assembly_method": (a.get("assembly_method") or "").replace("\t", " "),
        "bioproject": a.get("bioproject_accession", ""), "biosample": bs.get("accession", ""),
        "isolate": clean(bs.get("isolate", "") or o.get("infraspecific_names", {}).get("isolate", "") or bs.get("sample_name", "")),
        "sex": clean(bs.get("sex", "")), "submitter": a.get("submitter", ""),
        "refseq_accession": rs.get("accession", "") or pa.get("accession", ""),
        "refseq_annotation": rs.get("annot", "") or pa.get("annotation_name", ""), "refseq_annotation_date": rs.get("annot_date", ""),
        "refseq_status": rs.get("status", "") or pa.get("status", ""), "refseq_category": a.get("refseq_category", "") or rs.get("category", ""),
        "annotation_provider": (r.get("annotation_info") or {}).get("provider", ""),
    })

def n50_class(n): return "old" if n < OLD_MAX else ("new" if n >= NEW_MIN else "mid")

# collapse duplicate submissions into units
units = collections.defaultdict(list)
for x in rows:
    ind = x["biosample"] or ("iso:" + x["isolate"] if x["isolate"] else "acc:" + x["accession"])
    units[(x["species"], x["bioproject"], ind, n50_class(x["contig_n50"]))].append(x)
unit_rows = []
for key, members in units.items():
    if key[3] == "old":   # what older papers used: the earliest submission in the unit
        best = min(members, key=lambda x: (x["release_date"], x["contig_n50"]))
    else:                 # prefer the current version, then the best contig N50
        best = max(members, key=lambda x: (x["assembly_status"] == "current", x["contig_n50"], x["release_date"]))
    best = dict(best, n_collapsed=len(members), collapsed_accessions=",".join(sorted(m["accession"] for m in members)),
                n50_class=key[3], earliest_member_date=min(m["release_date"] for m in members))
    unit_rows.append(best)

rows_by_sp = collections.defaultdict(list)
for x in rows: rows_by_sp[x["species"]].append(x)
by_sp = collections.defaultdict(list)
for u in unit_rows: by_sp[u["species"]].append(u)

def same_ind(o, n):
    if o["biosample"] and o["biosample"] == n["biosample"]: return "same_biosample"
    if o["isolate"] and n["isolate"] and o["isolate"].lower() == n["isolate"].lower(): return "same_isolate_name"
    if not (o["biosample"] and n["biosample"]): return "unknown"
    return "different"

pairs = []
for sp, us in sorted(by_sp.items()):
    olds = [u for u in us if u["n50_class"] == "old"]
    news = [u for u in us if u["n50_class"] == "new"]
    if not olds or not news: continue
    old = min(olds, key=lambda u: (u["earliest_member_date"], u["contig_n50"]))
    worst = min(olds, key=lambda u: (u["contig_n50"], u["earliest_member_date"]))
    new = max(news, key=lambda u: (u["contig_n50"], u["release_date"]))
    p = {"species": sp, "tax_id_old": old["tax_id"], "tax_id_new": new["tax_id"],
         "n_units": len(us), "n_old_units": len(olds), "n_new_units": len(news),
         "strict_pair": old["contig_n50"] < 50_000 and new["contig_n50"] >= 5_000_000,
         "n50_fold": round(new["contig_n50"] / max(old["contig_n50"], 1), 1),
         "same_individual": same_ind(old, new), "same_bioproject": old["bioproject"] == new["bioproject"],
         "same_gca_number": num(old["accession"]) == num(new["accession"]),
         "subspecies_old": old["subspecies"], "subspecies_new": new["subspecies"],
         # both sides unlabelled -> unknown, not "yes"
         "subspecies_match": "unknown" if not (old["subspecies"] and new["subspecies"]) else ("yes" if old["subspecies"] == new["subspecies"] else "no"),
         "breed_old": old["breed"], "breed_new": new["breed"]}
    for tag, u in (("old", old), ("new", new)):
        for f in ("accession", "assembly_name", "release_date", "assembly_status", "assembly_level", "contig_n50", "scaffold_n50",
                  "total_length", "seq_tech", "tech_class", "assembly_method", "bioproject", "biosample", "isolate", "sex", "submitter",
                  "refseq_accession", "refseq_annotation", "refseq_annotation_date", "refseq_status", "refseq_category",
                  "annotation_provider", "atypical", "n_collapsed", "collapsed_accessions"):
            p[f"{f}_{tag}"] = u[f]
    # search every old-class assembly (not just unit representatives): an annotated later version can sit inside the old unit
    ann = [x for x in rows_by_sp[sp] if x["contig_n50"] < OLD_MAX and x["refseq_annotation"]]
    alt = min(ann, key=lambda x: (x["release_date"], x["contig_n50"])) if ann and not old["refseq_annotation"] else None
    p["annotated_old_alt_accession"] = alt["accession"] if alt else ""
    p["annotated_old_alt_annotation"] = alt["refseq_annotation"] if alt else ""
    p["annotated_old_alt_contig_n50"] = alt["contig_n50"] if alt else ""
    annn = [x for x in rows_by_sp[sp] if x["contig_n50"] >= NEW_MIN and x["refseq_annotation"]]
    altn = max(annn, key=lambda x: (x["assembly_status"] == "current", x["contig_n50"])) if annn and not new["refseq_annotation"] else None
    p["annotated_new_alt_accession"] = altn["accession"] if altn else ""
    p["annotated_new_alt_annotation"] = altn["refseq_annotation"] if altn else ""
    p["annotated_new_alt_contig_n50"] = altn["contig_n50"] if altn else ""
    p["worst_old_accession"] = worst["accession"] if worst is not old else ""
    p["worst_old_contig_n50"] = worst["contig_n50"] if worst is not old else ""
    pairs.append(p)

def write(path, rs):
    with open(path, "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(rs[0].keys()), delimiter="\t", lineterminator="\n"); wr.writeheader(); wr.writerows(rs)
write(os.path.join(out, "assembly_pairs.tsv"), pairs)
write(os.path.join(out, "assembly_units.tsv"), sorted(unit_rows, key=lambda u: (u["species"], u["release_date"])))

C = collections.Counter
summ = {
    "records_total": len(recs), "gca_records_all_versions": len(latest), "dropped": dict(drop), "kept_assemblies": len(rows),
    "units": len(unit_rows), "species_kept": len(by_sp), "pairs": len(pairs),
    "strict_pairs": sum(p["strict_pair"] for p in pairs),
    "same_individual": dict(C(p["same_individual"] for p in pairs)),
    "same_bioproject": sum(p["same_bioproject"] for p in pairs), "same_gca_number": sum(p["same_gca_number"] for p in pairs),
    "biosample_missing_old": sum(not p["biosample_old"] for p in pairs), "biosample_missing_new": sum(not p["biosample_new"] for p in pairs),
    "tech_unknown_old_strings": C(p["seq_tech_old"] for p in pairs if p["tech_class_old"] == "unknown").most_common(),
    "subspecies_match": dict(C(p["subspecies_match"] for p in pairs)),
    "tech_old": dict(C(p["tech_class_old"] for p in pairs)), "tech_new": dict(C(p["tech_class_new"] for p in pairs)),
    "old_has_refseq_annotation": sum(bool(p["refseq_annotation_old"]) for p in pairs),
    "new_has_refseq_annotation": sum(bool(p["refseq_annotation_new"]) for p in pairs),
    "old_or_alt_old_has_refseq_annotation": sum(bool(p["refseq_annotation_old"] or p["annotated_old_alt_accession"]) for p in pairs),
    "new_or_alt_new_has_refseq_annotation": sum(bool(p["refseq_annotation_new"] or p["annotated_new_alt_accession"]) for p in pairs),
    "both_refseq_annotation_incl_alt": sum(bool(p["refseq_annotation_old"] or p["annotated_old_alt_accession"]) and bool(p["refseq_annotation_new"] or p["annotated_new_alt_accession"]) for p in pairs),
    "both_refseq_annotation": sum(bool(p["refseq_annotation_old"]) and bool(p["refseq_annotation_new"]) for p in pairs),
    "old_status": dict(C(p["assembly_status_old"] for p in pairs)), "new_status": dict(C(p["assembly_status_new"] for p in pairs)),
    "old_level": dict(C(p["assembly_level_old"] for p in pairs)), "new_level": dict(C(p["assembly_level_new"] for p in pairs)),
    "old_year": dict(sorted(C(p["release_date_old"][:4] for p in pairs).items())),
    "new_year": dict(sorted(C(p["release_date_new"][:4] for p in pairs).items())),
    "median_contig_n50_old": st.median(p["contig_n50_old"] for p in pairs),
    "median_contig_n50_new": st.median(p["contig_n50_new"] for p in pairs),
    "median_fold": st.median(p["n50_fold"] for p in pairs),
    "worst_differs_from_oldest": sum(bool(p["worst_old_accession"]) for p in pairs),
    "old_submitters_top": C(p["submitter_old"] for p in pairs).most_common(12),
    "new_submitters_top": C(p["submitter_new"] for p in pairs).most_common(12),
}
json.dump(summ, open(os.path.join(out, "assembly_pairs_summary.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print(json.dumps(summ, indent=1, ensure_ascii=False))
