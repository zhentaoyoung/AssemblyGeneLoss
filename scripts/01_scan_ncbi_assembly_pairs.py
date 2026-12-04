"""Scan NCBI Datasets for all mammal (taxon 40674) assembly versions.

Usage: python 01_scan_ncbi_assembly_pairs.py [OUTDIR]
Writes to OUTDIR (default: current directory):
  mammal_assemblies.json          compact rows (tax_id, organism, accession, contig_n50, release_date, seq_tech)
  mammal_assembly_reports.jsonl   full dataset_report records, one per line (input for 02_select_pairs.py)
Prints how many species have an old (<100 kb) and a new (>=1 Mb) contig N50 assembly.
"""
import json, os, urllib.request, urllib.parse, collections, sys, time

outdir = sys.argv[1] if len(sys.argv) > 1 else "."
os.makedirs(outdir, exist_ok=True)
base = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/40674/dataset_report"
rows = []; tok = None
full = open(os.path.join(outdir, "mammal_assembly_reports.jsonl"), "w", encoding="utf-8")
while True:
    q = {"page_size": 1000, "filters.assembly_version": "all_assemblies"}
    if tok: q["page_token"] = tok
    for attempt in range(5):
        try:
            with urllib.request.urlopen(base + "?" + urllib.parse.urlencode(q), timeout=300) as r: d = json.load(r)
            break
        except Exception as e:
            print("retry", attempt, e, file=sys.stderr); time.sleep(10 * (attempt + 1))
    else:
        sys.exit("NCBI request failed 5 times")
    for rep in d.get("reports", []):
        full.write(json.dumps(rep) + "\n")
        o = rep.get("organism", {}); s = rep.get("assembly_stats", {}); a = rep.get("assembly_info", {})
        rows.append((o.get("tax_id"), o.get("organism_name"), rep.get("accession"), int(s.get("contig_n50", 0) or 0), a.get("release_date", ""), (a.get("sequencing_tech") or "")))
    tok = d.get("next_page_token")
    print(len(rows), file=sys.stderr)
    if not tok: break
full.close()
json.dump(rows, open(os.path.join(outdir, "mammal_assemblies.json"), "w"))
sp = collections.defaultdict(list)
for t, n, acc, n50, dt, tech in rows: sp[n].append((n50, dt, acc))
pair = [n for n, v in sp.items() if min(x[0] for x in v) < 100_000 and max(x[0] for x in v) >= 1_000_000]
pair2 = [n for n, v in sp.items() if min(x[0] for x in v) < 50_000 and max(x[0] for x in v) >= 5_000_000]
print("assemblies", len(rows), "species", len(sp))
print("species with old (<100 kb) and new (>=1 Mb) contig N50:", len(pair))
print("strict (<50 kb and >=5 Mb):", len(pair2))
print(sorted(pair2)[:80])
