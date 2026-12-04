"""Batch old-vs-new TOGA2 comparison for every TOGA2-ready pair species (hg38 reference).

Usage: python 05_batch_toga2_pairs.py RAW_DIR DERIVED_DIR [N_WORKERS]
Input : RAW_DIR/toga2/assemblies_and_species.tsv, DERIVED_DIR/toga2_match_summary.json (toga2_ready_species_list)
Output: RAW_DIR/toga2/hg38/<assembly dir>/{loss_summary,orthology_classification}.tsv  (downloaded, skipped if present)
        DERIVED_DIR/toga2_batch/<species>.{status_matrix,genes}.tsv + .summary.json   (via 04_compare_toga2_pair.py)
        DERIVED_DIR/toga2_batch_summary.tsv                                        one row per species

Choice per species: old = TOGA2 assembly with the lowest contig N50 below 100 kb (the poorest),
new = TOGA2 assembly with the highest contig N50 >= 1 Mb. Both are TOGA2 runs against human hg38.
"""
import concurrent.futures as cf, csv, json, os, subprocess, sys, time, urllib.request

raw, der = sys.argv[1], sys.argv[2]
nw = int(sys.argv[3]) if len(sys.argv) > 3 else 4
BASE = "https://genome.senckenberg.de/download/TOGA2/TOGA2/reference_human_hg38/"
FILES = ("loss_summary.tsv", "orthology_classification.tsv")
here = os.path.dirname(os.path.abspath(__file__))

T = [t for t in csv.DictReader(open(os.path.join(raw, "toga2", "assemblies_and_species.tsv"), encoding="utf-8"), delimiter="\t")
     if t["Taxonomic Lineage"].startswith("Mammalia")]
ready = json.load(open(os.path.join(der, "toga2_match_summary.json"), encoding="utf-8"))["toga2_ready_species_list"]
def n50(t):
    try: return int(t["contig N50 (bp)"])
    except Exception: return -1

jobs = []
for sp in ready:
    ts = [t for t in T if " ".join(t["Species"].split()[:2]) == sp]
    olds = [t for t in ts if 0 <= n50(t) < 100_000]; news = [t for t in ts if n50(t) >= 1_000_000]
    jobs.append((sp, min(olds, key=n50), max(news, key=n50)))

def fetch(d):
    out = os.path.join(raw, "toga2", "hg38", d); os.makedirs(out, exist_ok=True)
    for f in FILES:
        p = os.path.join(out, f)
        if os.path.exists(p) and os.path.getsize(p) > 1000: continue
        for a in range(4):
            try:
                req = urllib.request.Request(BASE + d + "/" + f, headers={"User-Agent": "Mozilla/5.0"})
                with urllib.request.urlopen(req, timeout=600) as r, open(p + ".part", "wb") as w: w.write(r.read())
                os.replace(p + ".part", p); break
            except Exception as e:
                print("retry", d, f, e, file=sys.stderr, flush=True); time.sleep(20 * (a + 1))
        else:
            raise RuntimeError(f"download failed: {d}/{f}")
    return out

outdir = os.path.join(der, "toga2_batch"); os.makedirs(outdir, exist_ok=True)
def run(job):
    sp, o, n = job
    od, nd = fetch(o["Directory Name"]), fetch(n["Directory Name"])
    pre = os.path.join(outdir, sp.replace(" ", "_"))
    subprocess.run([sys.executable, "-I", "-X", "utf8", os.path.join(here, "04_compare_toga2_pair.py"), od, nd, pre],
                   check=True, stdout=subprocess.DEVNULL)
    s = json.load(open(pre + ".summary.json"))
    row = {"species": sp, "old_assembly": o["Assembly name"], "old_accession": o["NCBI accession"], "old_source": o["Source of assembly"],
           "old_contig_n50": n50(o), "new_assembly": n["Assembly name"], "new_accession": n["NCBI accession"], "new_contig_n50": n50(n),
           "lineage": n["Taxonomic Lineage"]}
    row.update({k: v for k, v in s.items() if not isinstance(v, dict)})
    print("done", sp, s["lost_old"], s["lost_old_intact_new"], flush=True)
    return row

rows = []
with cf.ThreadPoolExecutor(nw) as ex:
    for fut in cf.as_completed([ex.submit(run, j) for j in jobs]):
        try: rows.append(fut.result())
        except Exception as e: print("FAILED", e, file=sys.stderr, flush=True)
rows.sort(key=lambda r: r["species"])
with open(os.path.join(der, "toga2_batch_summary.tsv"), "w", encoding="utf-8", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
print("species done:", len(rows), "of", len(jobs))
