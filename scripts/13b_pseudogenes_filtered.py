"""TOGA2 processed-pseudogene counts, old vs new, after removing calls that are not comparable between assemblies.

Usage: python 13b_pseudogenes_filtered.py RAW_DIR DERIVED_V2_DIR [MIN_SCAFFOLD=20000] [MIN_COV=0.5]
Inputs : DERIVED_V2_DIR/toga2_sample.tsv (03b; matched pairs), RAW_DIR/toga2/assemblies_and_species.tsv,
         RAW_DIR/toga2/hg38/<dir>/processed_pseudogenes.bed (downloaded if missing),
         RAW_DIR/toga2/hg38/<dir>/chrom.sizes (TOGA2 Genomes folder; downloaded if missing),
         RAW_DIR/external/toga2_ref_hg38/hg38/hg38.toga.transcripts.bed (parent CDS length)
Output : DERIVED_V2_DIR/toga2_pseudogenes_filtered_by_species.tsv, DERIVED_V2_DIR/toga2_pseudogenes_filtered_stats.json
raw merged-interval counts (script 13) mix real retrocopies with fragments of the same copy on short
scaffolds and partial projections. Here a call is kept only if (a) its scaffold is >= MIN_SCAFFOLD bp and
(b) its aligned blocks cover >= MIN_COV of the parent transcript's CDS; kept calls are merged per chrom+strand
(any overlap) into loci. Counts are compared old vs new per species (Wilcoxon signed-rank, normal approximation
with tie and continuity correction, as in 13).
"""
import collections, csv, json, math, os, statistics as st, sys, urllib.request

raw, der = sys.argv[1], sys.argv[2]
MIN_SC = int(sys.argv[3]) if len(sys.argv) > 3 else 20000; MIN_COV = float(sys.argv[4]) if len(sys.argv) > 4 else 0.5
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
cds = {}
for l in open(os.path.join(raw, "external", "toga2_ref_hg38", "hg38", "hg38.toga.transcripts.bed")):
    c = l.rstrip("\n").split("\t"); ts, te, s0 = int(c[6]), int(c[7]), int(c[1]); n = 0
    for size, start in zip(c[10].rstrip(",").split(","), c[11].rstrip(",").split(",")):
        a = s0 + int(start); n += max(0, min(a + int(size), te) - max(a, ts))
    cds[c[3]] = n

def get(url, path):
    if os.path.exists(path) and os.path.getsize(path) > 0: return
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=600) as r, open(path + ".part", "wb") as w: w.write(r.read())
    os.replace(path + ".part", path)

def count(d):
    base = os.path.join(raw, "toga2", "hg38", d); os.makedirs(base, exist_ok=True)
    get(f"https://genome.senckenberg.de/download/TOGA2/TOGA2/reference_human_hg38/{d}/processed_pseudogenes.bed", os.path.join(base, "processed_pseudogenes.bed"))
    get(f"https://genome.senckenberg.de/download/TOGA2/Genomes/Mammalia/{d}/chrom.sizes", os.path.join(base, "chrom.sizes"))
    L = {x.split()[0]: int(x.split()[1]) for x in open(os.path.join(base, "chrom.sizes")) if x.strip()}
    raw_n = kept = 0; iv = collections.defaultdict(list)
    for l in open(os.path.join(base, "processed_pseudogenes.bed")):
        c = l.rstrip("\n").split("\t"); raw_n += 1
        tx = "#".join(c[3].split("#")[:2]); parent = cds.get(tx, 0)
        aligned = sum(int(x) for x in c[10].rstrip(",").split(",") if x)
        if L.get(c[0], 0) < MIN_SC or not parent or aligned / parent < MIN_COV: continue
        kept += 1; iv[(c[0], c[5])].append((int(c[1]), int(c[2])))
    loci = 0
    for v in iv.values():
        v.sort(); ce = -1
        for s, e in v:
            if s >= ce: loci += 1; ce = e
            else: ce = max(ce, e)
    return raw_n, kept, loci

def wilcoxon(d):
    nz = [x for x in d if x]; n = len(nz); a = sorted(range(n), key=lambda i: abs(nz[i])); r = [0.0] * n; i = 0
    while i < n:
        j = i
        while j + 1 < n and abs(nz[a[j + 1]]) == abs(nz[a[i]]): j += 1
        for k in range(i, j + 1): r[a[k]] = (i + j) / 2 + 1
        i = j + 1
    wp = sum(rk for x, rk in zip(nz, r) if x > 0); tie = sum(t ** 3 - t for t in collections.Counter(abs(x) for x in nz).values())
    mu = n * (n + 1) / 4; se = math.sqrt((n * (n + 1) * (2 * n + 1) - tie / 2) / 24); z = (wp - mu) / se
    z = z - 0.5 / se if z > 0 else z + 0.5 / se
    return {"n_nonzero": n, "W_plus": wp, "z": round(z, 3), "p": math.erfc(abs(z) / math.sqrt(2))}

S = list(csv.DictReader(open(os.path.join(der, "toga2_sample.tsv"), encoding="utf-8"), delimiter="\t"))
rows = []
for s in S:
    o = count(s["matched_old_dir"]); n = count(s["matched_new_dir"])
    rows.append({"species": s["species"], "old_assembly": s["matched_old_assembly"], "new_assembly": s["matched_new_assembly"],
                 "old_calls": o[0], "old_kept": o[1], "old_loci": o[2], "new_calls": n[0], "new_kept": n[1], "new_loci": n[2]})
    print(s["species"], o, n, flush=True)
with open(os.path.join(der, "toga2_pseudogenes_filtered_by_species.tsv"), "w", encoding="utf-8", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
stats = {"n_species": len(rows), "min_scaffold_bp": MIN_SC, "min_parent_cds_cov": MIN_COV,
         "median_old_calls": st.median(r["old_calls"] for r in rows), "median_new_calls": st.median(r["new_calls"] for r in rows),
         "median_old_loci_filtered": st.median(r["old_loci"] for r in rows), "median_new_loci_filtered": st.median(r["new_loci"] for r in rows),
         "species_more_loci_in_old": sum(r["old_loci"] > r["new_loci"] for r in rows),
         "species_more_loci_in_new": sum(r["new_loci"] > r["old_loci"] for r in rows),
         "wilcoxon_new_minus_old_filtered_loci": wilcoxon([r["new_loci"] - r["old_loci"] for r in rows])}
json.dump(stats, open(os.path.join(der, "toga2_pseudogenes_filtered_stats.json"), "w"), indent=1); print(json.dumps(stats, indent=1))
