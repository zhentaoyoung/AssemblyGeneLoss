"""TOGA-independent quality metrics for the old/new TOGA2 assemblies of the 68-species batch.

Usage: python 14a_gap_fraction.py RAW_DIR DERIVED_DIR
Input : DERIVED_DIR/toga2_batch_table.tsv, RAW_DIR/toga2/assemblies_and_species.tsv, RAW_DIR/mammal_assembly_reports.jsonl
Output: DERIVED_DIR/toga2_batch_ncbi_quality.tsv
For assemblies with an NCBI accession (GCA/GCF; matched exactly, else by accession number), reports
gap_fraction = 1 - total_ungapped_length / total_sequence_length, number of contigs and scaffolds, and genome coverage.
DNA Zoo assemblies have no NCBI record and get NA.
"""
import csv, json, os, sys

raw, der = sys.argv[1], sys.argv[2]
B = list(csv.DictReader(open(os.path.join(der, "toga2_batch_table.tsv"), encoding="utf-8"), delimiter="\t"))
T = {t["Assembly name"]: t for t in csv.DictReader(open(os.path.join(raw, "toga2", "assemblies_and_species.tsv"), encoding="utf-8"), delimiter="\t")}
meta, by_num = {}, {}
for l in open(os.path.join(raw, "mammal_assembly_reports.jsonl"), encoding="utf-8"):
    r = json.loads(l); s = r["assembly_stats"]
    m = {"total": int(s.get("total_sequence_length") or 0), "ungapped": int(s.get("total_ungapped_length") or 0),
         "n_contigs": s.get("number_of_contigs", ""), "n_scaffolds": s.get("number_of_scaffolds", ""), "coverage": s.get("genome_coverage", "")}
    meta[r["accession"]] = m; by_num.setdefault(r["accession"].split("_")[1].split(".")[0], m)

out = []
for b in B:
    row = {"species": b["species"]}
    for tag in ("old", "new"):
        acc = T[b[f"{tag}_assembly"]]["NCBI accession"]
        m = meta.get(acc) or (by_num.get(acc.split("_")[1].split(".")[0]) if "_" in acc else None)
        row[f"{tag}_accession"] = acc
        row[f"{tag}_gap_fraction"] = round(1 - m["ungapped"] / m["total"], 5) if m and m["total"] else "NA"
        row[f"{tag}_n_contigs"] = m["n_contigs"] if m else "NA"
        row[f"{tag}_coverage"] = m["coverage"] if m else "NA"
    out.append(row)
with open(os.path.join(der, "toga2_batch_ncbi_quality.tsv"), "w", encoding="utf-8", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
print("old with gap fraction:", sum(r["old_gap_fraction"] != "NA" for r in out), "of", len(out))
