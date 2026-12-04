"""Batch old-vs-new TOGA2 comparison over the sample defined by 03b (hg38 reference), for one pair choice.

Usage: python 05b_batch_from_sample.py RAW_DIR OUT_DIR MODE [N_WORKERS]
MODE  : matched (primary: old assembly most likely used by published work) or poorest (sensitivity: lowest-N50 old)
Input : OUT_DIR/toga2_sample.tsv (03b), RAW_DIR/toga2/assemblies_and_species.tsv
Output: RAW_DIR/toga2/hg38/<dir>/{loss_summary,orthology_classification}.tsv (downloaded if missing)
        OUT_DIR/toga2_batch_<MODE>/<species>.{status_matrix,genes}.tsv + .summary.json (via 04_compare_toga2_pair.py)
        OUT_DIR/toga2_batch_summary_<MODE>.tsv (one row per species)
Exits non-zero if any species fails.
"""
import concurrent.futures as cf, csv, json, os, subprocess, sys, time, urllib.request

raw, out, mode = sys.argv[1], sys.argv[2], sys.argv[3]
nw = int(sys.argv[4]) if len(sys.argv) > 4 else 4
assert mode in ("matched", "poorest")
BASE = "https://genome.senckenberg.de/download/TOGA2/TOGA2/reference_human_hg38/"
here = os.path.dirname(os.path.abspath(__file__))
S = list(csv.DictReader(open(os.path.join(out, "toga2_sample.tsv"), encoding="utf-8"), delimiter="\t"))
T = {t["Directory Name"]: t for t in csv.DictReader(open(os.path.join(raw, "toga2", "assemblies_and_species.tsv"), encoding="utf-8"), delimiter="\t")}

# a table counts as complete only if it ends with a newline and has a plausible number of lines
# S2-7; the smallest complete hg38 tables in the 82-species sample have 120,820 and 47,128 lines
MIN_LINES = {"loss_summary.tsv": 40000, "orthology_classification.tsv": 20000}
def complete(p, f):
    if not os.path.exists(p): return False
    b = open(p, "rb").read(); return b.endswith(b"\n") and b.count(b"\n") >= MIN_LINES[f]
def fetch(d):
    o = os.path.join(raw, "toga2", "hg38", d); os.makedirs(o, exist_ok=True)
    for f in ("loss_summary.tsv", "orthology_classification.tsv"):
        p = os.path.join(o, f)
        if complete(p, f): continue
        for a in range(4):
            try:
                req = urllib.request.Request(BASE + d + "/" + f, headers={"User-Agent": "Mozilla/5.0"})
                with urllib.request.urlopen(req, timeout=600) as r, open(p + ".part", "wb") as w: w.write(r.read())
                os.replace(p + ".part", p); break
            except Exception as e:
                print("retry", d, f, e, file=sys.stderr, flush=True); time.sleep(20 * (a + 1))
        else: raise RuntimeError(f"download failed: {d}/{f}")
        if not complete(p, f): raise RuntimeError(f"incomplete table after download: {d}/{f}")
    return o

od = os.path.join(out, f"toga2_batch_{mode}"); os.makedirs(od, exist_ok=True)
def run(s):
    o_dir, n_dir = s[f"{mode}_old_dir"], s[f"{mode}_new_dir"]
    pre = os.path.join(od, s["species"].replace(" ", "_"))
    subprocess.run([sys.executable, "-I", "-X", "utf8", os.path.join(here, "04_compare_toga2_pair.py"), fetch(o_dir), fetch(n_dir), pre],
                   check=True, stdout=subprocess.DEVNULL)
    sm = json.load(open(pre + ".summary.json"))
    to, tn = T[o_dir], T[n_dir]
    row = {"species": s["species"], "mode": mode, "matched_how": s["matched_how"],
           "old_assembly": to["Assembly name"], "old_accession": to["NCBI accession"], "old_source": to["Source of assembly"],
           "old_species": to["Species"], "old_contig_n50": int(to["contig N50 (bp)"]), "old_date": to["Assembly submission date"],
           "old_anc_inact": to["No. ancestral genes with inactivating mutations"], "old_anc_miss": to["No. ancestral genes with missing sequences"],
           "new_assembly": tn["Assembly name"], "new_accession": tn["NCBI accession"], "new_species": tn["Species"],
           "new_contig_n50": int(tn["contig N50 (bp)"]), "subspecies_match": s[f"{mode}_subspecies_match"], "old_after_new": s[f"{mode}_old_after_new"], "lineage": tn["Taxonomic Lineage"]}
    row.update({k: v for k, v in sm.items() if not isinstance(v, dict)})
    return row

rows, failed = [], []
with cf.ThreadPoolExecutor(nw) as ex:
    futs = {ex.submit(run, s): s["species"] for s in S}
    for f in cf.as_completed(futs):
        try: rows.append(f.result()); print("done", futs[f], flush=True)
        except Exception as e: failed.append(futs[f]); print("FAILED", futs[f], e, file=sys.stderr, flush=True)
if failed: sys.exit(f"failed species (no summary written): {failed}")
rows.sort(key=lambda r: r["species"])
with open(os.path.join(out, f"toga2_batch_summary_{mode}.tsv"), "w", encoding="utf-8", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
print(f"{mode}: species done {len(rows)} of {len(S)}")
