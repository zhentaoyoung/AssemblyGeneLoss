"""Rebuild the Hoffman2 download list for the conserved-protein panel (hpc/panel83_fetch.sh) and check the copy used.

Usage: python 22_panel83_list.py RAW_DIR DERIVED_V2 PANEL68_LIST [USED_LIST]
Inputs : DERIVED_V2/toga2_sample.tsv (03b; matched old/new TOGA2 directories), RAW_DIR/toga2/assemblies_and_species.tsv,
         PANEL68_LIST (the earlier v1 download list: species, old/new, assembly name, source, accession, TOGA2 dir)
Output : stdout = panel83_list.tsv rows: species, old/new, assembly name, source (ncbi if the TOGA2 entry has a
         GCA_/GCF_ accession, else 2bit from the TOGA2 server), accession, TOGA2 dir, reuse (assembly name when the v1
         file genomes/<species>.<old|new>.* holds the same assembly and can be hard-linked, else empty).
         With USED_LIST, compares the rebuilt list with the list actually used and reports differences (stderr).
The list actually used (panel83_list.tsv) was written before 03b excluded Balaenoptera ricei and has its two rows in addition;
they are ignored downstream. Otherwise it is identical to this rebuild (checked 2026-12-02).
"""
import csv, os, sys
raw, der, p68 = sys.argv[1:4]; used = sys.argv[4] if len(sys.argv) > 4 else None
T = {t["Directory Name"]: t for t in csv.DictReader(open(os.path.join(raw, "toga2", "assemblies_and_species.tsv"), encoding="utf-8"), delimiter="\t")}
S = list(csv.DictReader(open(os.path.join(der, "toga2_sample.tsv"), encoding="utf-8"), delimiter="\t"))
v1 = {(r[0], r[1]): r[2] for r in csv.reader(open(p68, encoding="utf-8"), delimiter="\t")}
rows = []
for s in S:
    sp = s["species"].replace(" ", "_")
    for tag in ("old", "new"):
        d = s[f"matched_{tag}_dir"]; t = T[d]; acc = t["NCBI accession"]; name = t["Assembly name"]
        ncbi = acc.startswith(("GCA_", "GCF_"))
        rows.append([sp, tag, name, "ncbi" if ncbi else "2bit", acc if ncbi else "NA", d, name if v1.get((sp, tag)) == name else ""])
w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n"); w.writerows(rows)
if used:
    U = {(r[0], r[1]): r for r in csv.reader(open(used, encoding="utf-8"), delimiter="\t")}
    R = {(r[0], r[1]): r for r in rows}
    diff = [(k, U.get(k), R.get(k)) for k in sorted(set(U) | set(R)) if U.get(k) != R.get(k)]
    print(f"rebuilt {len(R)} rows, used {len(U)} rows, differing {len(diff)}", file=sys.stderr)
    for k, u, r in diff[:20]: print("DIFF", k, "used:", u, "rebuilt:", r, file=sys.stderr)
