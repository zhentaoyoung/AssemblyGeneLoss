"""Compare TOGA2 processed-pseudogene (retrocopy) calls between old and new assemblies.

Usage: python 13_toga2_pseudogenes.py RAW_DIR DERIVED_DIR
Input : DERIVED_DIR/toga2_batch_summary.tsv (one row per species; old/new assembly names and contig N50)
        RAW_DIR/toga2/assemblies_and_species.tsv (Assembly name -> Directory Name)
        processed_pseudogenes.bed for each assembly, downloaded from
        https://genome.senckenberg.de/download/TOGA2/TOGA2/reference_human_hg38/<Directory Name>/processed_pseudogenes.bed
        into RAW_DIR/toga2/hg38/<Directory Name>/ (skipped when the file already exists and is > 1000 bytes)
Output: DERIVED_DIR/toga2_pseudogenes_by_species.tsv
        DERIVED_DIR/toga2_pseudogenes_by_gene.tsv   (species, gene, n_old, n_new)
        DERIVED_DIR/toga2_pseudogenes_stats.json

BED has no header. name = <reference transcript>#<gene symbol>#<projection id>[#retro].
One line is one processed-pseudogene projection. A locus merges lines that overlap on the same
chrom and strand (half-open intervals; any shared base). Assembly totals merge across genes.
A gene's locus count merges only that gene's lines. The per-gene Spearman uses genes present in
either assembly of that species (the missing count is 0).

Across species, the Wilcoxon signed-rank test is on (new - old) assembly-level merged-locus
counts: normal approximation, zeros dropped, average ranks, tie correction, continuity
correction (same z as scipy.stats.wilcoxon with method='approx', zero_method='wilcox',
correction=True). Spearman rho is between log10(new/old merged-locus ratio) and
log10(old contig N50), with a two-sided permutation p-value (10,000 shuffles of the N50
ranks, random.Random(1), p = (hits+1)/(n+1)).
"""
import collections, csv, json, math, os, random, statistics, sys, time, urllib.request
import concurrent.futures as cf

BASE = "https://genome.senckenberg.de/download/TOGA2/TOGA2/reference_human_hg38/"
N_PERM = 10000
SPECIES_FIELDS = [
    "species", "old_assembly", "new_assembly", "old_contig_n50", "new_contig_n50",
    "old_n_lines", "new_n_lines", "old_n_loci", "new_n_loci", "old_n_genes", "new_n_genes",
    "old_merged_bp", "new_merged_bp", "n_genes_union", "n_genes_more_old", "n_genes_more_new",
    "n_genes_equal", "spearman_per_gene_loci",
]


def rank(v):
    """Average ranks, 0-based. A constant shift does not change a Pearson correlation."""
    s = sorted(range(len(v)), key=lambda i: v[i])
    out = [0.0] * len(v)
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and v[s[j + 1]] == v[s[i]]:
            j += 1
        for k in range(i, j + 1):
            out[s[k]] = (i + j) / 2
        i = j + 1
    return out


def pearson(a, b):
    ma, mb = statistics.mean(a), statistics.mean(b)
    da = sum((x - ma) ** 2 for x in a)
    db = sum((y - mb) ** 2 for y in b)
    if da == 0 or db == 0:
        return float("nan")
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / math.sqrt(da * db)


def spearman(x, y):
    return pearson(rank(x), rank(y))


def spearman_perm(x, y, nperm=N_PERM):
    rx, ry = rank(x), rank(y)
    rho = pearson(rx, ry)
    rnd = random.Random(1)
    yy = ry[:]
    hits = 0
    thresh = abs(rho) - 1e-12
    for _ in range(nperm):
        rnd.shuffle(yy)
        if abs(pearson(rx, yy)) >= thresh:
            hits += 1
    return rho, hits, (hits + 1) / (nperm + 1)


def wilcoxon_signed_rank(diffs):
    """Two-sided Wilcoxon signed-rank, normal approximation with tie and continuity correction.

    Zeros are dropped. Ranks are average ranks of the absolute differences. The tie term is
    sum(t^3 - t) and enters the variance as /48, matching scipy.stats._wilcoxon.
    """
    nz = [d for d in diffs if d != 0]
    n = len(nz)
    if n == 0:
        raise RuntimeError("Wilcoxon undefined: every paired difference is zero")
    abs_d = [abs(d) for d in nz]
    ranks = [r + 1.0 for r in rank(abs_d)]  # Wilcoxon ranks are 1-based
    w_plus = sum(rk for d, rk in zip(nz, ranks) if d > 0)
    w_minus = sum(rk for d, rk in zip(nz, ranks) if d < 0)
    tie_correct = sum(t ** 3 - t for t in collections.Counter(abs_d).values())
    mu = n * (n + 1) * 0.25
    se = math.sqrt((n * (n + 1) * (2 * n + 1) - tie_correct / 2) / 24)
    z = (w_plus - mu) / se
    if z > 0:
        z -= 0.5 / se
    elif z < 0:
        z += 0.5 / se
    p = min(1.0, math.erfc(abs(z) / math.sqrt(2)))
    return {
        "method": "normal approximation with tie correction and continuity correction (stdlib; zeros dropped; average ranks; same z as scipy.stats.wilcoxon method=approx, zero_method=wilcox, correction=True)",
        "n_pairs": len(diffs),
        "n_nonzero": n,
        "W_plus": w_plus,
        "W_minus": w_minus,
        "statistic_min_W": min(w_plus, w_minus),
        "z": z,
        "p_two_sided": p,
    }


def merged_loci(intervals):
    """Merge any overlap on the same chrom and strand. Half-open, so adjacent spans stay separate."""
    groups = collections.defaultdict(list)
    for chrom, start, end, strand in intervals:
        groups[(chrom, strand)].append((start, end))
    n_loci = 0
    total_bp = 0
    for ivs in groups.values():
        ivs.sort()
        cs, ce = ivs[0]
        for s, e in ivs[1:]:
            if s < ce:
                if e > ce:
                    ce = e
            else:
                n_loci += 1
                total_bp += ce - cs
                cs, ce = s, e
        n_loci += 1
        total_bp += ce - cs
    return n_loci, total_bp


def gene_symbol(name):
    """transcript#gene#projection, or transcript#gene. A bare transcript#chainId is not a gene."""
    bits = name.split("#")
    if len(bits) >= 3 and bits[1]:
        return bits[1]
    if len(bits) == 2 and bits[1] and not bits[1].isdigit():
        return bits[1]
    return None


def load_bed(path):
    intervals = []
    by_gene = collections.defaultdict(list)
    n_lines = 0
    opener = gzip_open if _is_gzip(path) else open
    with opener(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.strip() or line[0] in "#":
                continue
            if line.startswith(("track", "browser")):
                continue
            n_lines += 1
            parts = line.rstrip("\n\r").split("\t")
            if len(parts) < 6:
                parts = line.split()
            if len(parts) < 6:
                raise RuntimeError(f"{path}: line {n_lines} has fewer than 6 fields")
            chrom, name, strand = parts[0], parts[3], parts[5]
            try:
                start, end = int(parts[1]), int(parts[2])
            except ValueError as e:
                raise RuntimeError(f"{path}: line {n_lines} coordinates are not integers") from e
            if end < start:
                start, end = end, start
            rec = (chrom, start, end, strand)
            intervals.append(rec)
            gene = gene_symbol(name)
            if gene:
                by_gene[gene].append(rec)
    return n_lines, intervals, by_gene


def _is_gzip(path):
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def gzip_open(path, encoding, errors):
    import gzip
    return gzip.open(path, "rt", encoding=encoding, errors=errors)


def looks_like_bed(path):
    try:
        opener = gzip_open if _is_gzip(path) else open
        with opener(path, encoding="utf-8", errors="replace") as fh:
            line = fh.readline()
    except OSError:
        return False
    if not line or line[0] in "<{":
        return False
    parts = line.split()
    if len(parts) < 6:
        return False
    try:
        int(parts[1]); int(parts[2])
    except ValueError:
        return False
    return True


def directory_name(by_name, assembly, species):
    cands = by_name.get(assembly)
    if not cands:
        raise SystemExit(f"assembly not in TOGA2 list: {assembly} ({species})")
    hit = [t for t in cands if " ".join(t["Species"].split()[:2]) == species]
    use = hit or cands
    dirs = sorted({t["Directory Name"] for t in use})
    if len(dirs) != 1:
        raise SystemExit(f"ambiguous Directory Name for {species} {assembly}: {dirs}")
    return dirs[0]


def fetch(raw, directory):
    """Download one BED. Returns (directory, status, error) with status in {skip, ok, fail}."""
    dest_dir = os.path.join(raw, "toga2", "hg38", directory)
    os.makedirs(dest_dir, exist_ok=True)
    dest = os.path.join(dest_dir, "processed_pseudogenes.bed")
    if os.path.exists(dest) and os.path.getsize(dest) > 1000:
        return directory, "skip", None
    url = BASE + directory + "/processed_pseudogenes.bed"
    err = "not attempted"
    part = dest + ".part"
    for attempt in range(4):  # first try plus 3 retries
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0", "Accept-Encoding": "identity"})
            with urllib.request.urlopen(req, timeout=600) as resp, open(part, "wb") as out:
                while True:
                    chunk = resp.read(1 << 20)
                    if not chunk:
                        break
                    out.write(chunk)
            if not looks_like_bed(part):
                raise RuntimeError(f"response is not a BED ({os.path.getsize(part)} bytes)")
            os.replace(part, dest)
            return directory, "ok", None
        except Exception as e:
            err = str(e)
            print(f"retry {directory} attempt {attempt + 1}: {e}", file=sys.stderr, flush=True)
            try:
                if os.path.exists(part):
                    os.remove(part)
            except OSError:
                pass
            if attempt < 3:
                time.sleep(5 * (attempt + 1))
    return directory, "fail", err


def summarise_assembly(path):
    n_lines, intervals, by_gene = load_bed(path)
    n_loci, total_bp = merged_loci(intervals) if intervals else (0, 0)
    counts = {g: merged_loci(ivs)[0] for g, ivs in by_gene.items()}
    return n_lines, n_loci, len(counts), total_bp, counts


def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: python 13_toga2_pseudogenes.py RAW_DIR DERIVED_DIR")
    raw, der = sys.argv[1], sys.argv[2]
    summary_path = os.path.join(der, "toga2_batch_summary.tsv")
    asm_path = os.path.join(raw, "toga2", "assemblies_and_species.tsv")
    with open(summary_path, encoding="utf-8", newline="") as fh:
        summary = list(csv.DictReader(fh, delimiter="\t"))
    by_name = collections.defaultdict(list)
    with open(asm_path, encoding="utf-8", newline="") as fh:
        for t in csv.DictReader(fh, delimiter="\t"):
            by_name[t["Assembly name"]].append(t)

    jobs = []
    for r in summary:
        sp = r["species"]
        old_dir = directory_name(by_name, r["old_assembly"], sp)
        new_dir = directory_name(by_name, r["new_assembly"], sp)
        jobs.append((r, old_dir, new_dir))
    dirs = sorted({d for _, a, b in jobs for d in (a, b)})
    print(f"species {len(jobs)}; BED files {len(dirs)}", file=sys.stderr, flush=True)

    status = {}
    with cf.ThreadPoolExecutor(4) as ex:
        futs = [ex.submit(fetch, raw, d) for d in dirs]
        done = 0
        for fut in cf.as_completed(futs):
            directory, st, err = fut.result()
            status[directory] = (st, err)
            done += 1
            print(f"[{done}/{len(dirs)}] {st} {directory}", file=sys.stderr, flush=True)

    failures = []
    for r, old_dir, new_dir in jobs:
        for label, d in (("old", old_dir), ("new", new_dir)):
            st, err = status[d]
            if st == "fail":
                failures.append({"species": r["species"], "which": label, "assembly": r[f"{label}_assembly"], "directory": d, "error": err})
    if failures:
        print(json.dumps({"download_failures": failures}, indent=1))
        raise SystemExit(1)

    os.makedirs(der, exist_ok=True)
    gene_path = os.path.join(der, "toga2_pseudogenes_by_gene.tsv")
    rows = []
    sum_old, sum_new = collections.Counter(), collections.Counter()
    sanity_lines = None
    with open(gene_path, "w", encoding="utf-8", newline="\n") as gf:
        gw = csv.DictWriter(gf, fieldnames=["species", "gene", "n_old", "n_new"], delimiter="\t", lineterminator="\n")
        gw.writeheader()
        for r, old_dir, new_dir in sorted(jobs, key=lambda j: j[0]["species"]):
            sp = r["species"]
            old_path = os.path.join(raw, "toga2", "hg38", old_dir, "processed_pseudogenes.bed")
            new_path = os.path.join(raw, "toga2", "hg38", new_dir, "processed_pseudogenes.bed")
            o_lines, o_loci, o_genes, o_bp, o_counts = summarise_assembly(old_path)
            n_lines, n_loci, n_genes, n_bp, n_counts = summarise_assembly(new_path)
            if sp == "Myotis lucifugus" and r["new_assembly"] == "HLmyoLuc2":
                sanity_lines = n_lines
                print(f"sanity Myotis lucifugus HLmyoLuc2 lines={n_lines}", file=sys.stderr, flush=True)
            genes = sorted(set(o_counts) | set(n_counts))
            more_old = more_new = equal = 0
            xs, ys = [], []
            for g in genes:
                a, b = o_counts.get(g, 0), n_counts.get(g, 0)
                xs.append(a); ys.append(b)
                sum_old[g] += a; sum_new[g] += b
                if a > b:
                    more_old += 1
                elif b > a:
                    more_new += 1
                else:
                    equal += 1
                gw.writerow({"species": sp, "gene": g, "n_old": a, "n_new": b})
            rho = spearman(xs, ys) if len(genes) >= 2 else float("nan")
            rows.append({
                "species": sp, "old_assembly": r["old_assembly"], "new_assembly": r["new_assembly"],
                "old_contig_n50": int(r["old_contig_n50"]), "new_contig_n50": int(r["new_contig_n50"]),
                "old_n_lines": o_lines, "new_n_lines": n_lines, "old_n_loci": o_loci, "new_n_loci": n_loci,
                "old_n_genes": o_genes, "new_n_genes": n_genes, "old_merged_bp": o_bp, "new_merged_bp": n_bp,
                "n_genes_union": len(genes), "n_genes_more_old": more_old, "n_genes_more_new": more_new,
                "n_genes_equal": equal, "spearman_per_gene_loci": rho,
            })
            print(f"done {sp} loci {o_loci} -> {n_loci} lines {o_lines} -> {n_lines}", file=sys.stderr, flush=True)

    with open(os.path.join(der, "toga2_pseudogenes_by_species.tsv"), "w", encoding="utf-8", newline="\n") as fh:
        w = csv.DictWriter(fh, fieldnames=SPECIES_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for row in rows:
            out = dict(row)
            out["spearman_per_gene_loci"] = f"{row['spearman_per_gene_loci']:.6f}"
            w.writerow(out)

    old_loci = [row["old_n_loci"] for row in rows]
    new_loci = [row["new_n_loci"] for row in rows]
    log_ratio, log_n50 = [], []
    for row in rows:
        if row["old_n_loci"] > 0 and row["new_n_loci"] > 0 and row["old_contig_n50"] > 0:
            log_ratio.append(math.log10(row["new_n_loci"] / row["old_n_loci"]))
            log_n50.append(math.log10(row["old_contig_n50"]))
    rho, hits, p_perm = spearman_perm(log_ratio, log_n50)
    excess_new, excess_old = [], []
    for g in set(sum_old) | set(sum_new):
        d = sum_new[g] - sum_old[g]
        rec = {"gene": g, "excess": abs(d), "sum_old": sum_old[g], "sum_new": sum_new[g]}
        if d > 0:
            excess_new.append(rec)
        elif d < 0:
            excess_old.append(rec)
    excess_new.sort(key=lambda rec: (-rec["excess"], rec["gene"]))
    excess_old.sort(key=lambda rec: (-rec["excess"], rec["gene"]))
    stats = {
        "n_species": len(rows),
        "median_old_merged_loci": statistics.median(old_loci),
        "median_new_merged_loci": statistics.median(new_loci),
        "n_species_more_loci_in_new": sum(b > a for a, b in zip(old_loci, new_loci)),
        "n_species_more_loci_in_old": sum(a > b for a, b in zip(old_loci, new_loci)),
        "n_species_loci_equal": sum(a == b for a, b in zip(old_loci, new_loci)),
        "wilcoxon_new_minus_old_merged_loci": wilcoxon_signed_rank([b - a for a, b in zip(old_loci, new_loci)]),
        "spearman_log10_merged_locus_ratio_vs_log10_old_contig_n50": {
            "rho": rho, "n": len(log_ratio), "n_permutations": N_PERM, "n_hits": hits,
            "p_two_sided": p_perm, "p_formula": "(hits+1)/(n_permutations+1)", "rng": "random.Random(1)",
        },
        "top20_genes_excess_loci_in_new": excess_new[:20],
        "top20_genes_excess_loci_in_old": excess_old[:20],
        "download_failures": [],
        "sanity_myotis_lucifugus_HLmyoLuc2_lines": sanity_lines,
    }
    with open(os.path.join(der, "toga2_pseudogenes_stats.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(stats, fh, indent=1)
        fh.write("\n")
    print(json.dumps(stats, indent=1))
    if sanity_lines != 26508:
        print(f"SANITY FAIL: Myotis lucifugus HLmyoLuc2 lines={sanity_lines}, expected 26508", file=sys.stderr)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
