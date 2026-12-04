"""Read-depth test for the little brown bat TP53 duplication, from hpc/tp53_popdepth_map.sh output.

Usage: python 10_tp53_popdepth.py DEPTH_DIR OUT_TSV
DEPTH_DIR holds <run>.win2kb.tsv (run, window start, mean depth at MAPQ>=20) over HiFi SUPER__17:12.5-14.5 Mb.
Baseline = median depth of windows outside 13.35-13.55 Mb. Reports depth/baseline for:
  TP53 gene              SUPER__17:13,425,826-13,430,173 (TOGA2 annotation on HLmyoLuc2)
  DNA Zoo-matched block  SUPER__17:13,424,673-13,452,524 (the HiFi segment that the 69-kb two-copy DNA Zoo block aligns to)
A duplication carried by an individual should give ~1.5 (heterozygous) or ~2 (homozygous); ~1 means single copy.
p_het_dup / p_hom_dup: share of flank blocks scaled by 1.5 / 2 that are <= the observed ratio (one-sided).
Also prints the 2-kb depth ratio profile for 13.40-13.48 Mb.
"""
import csv, glob, os, statistics as st, sys

d, out = sys.argv[1], sys.argv[2]
REG = {"TP53_gene": (13425826, 13430173), "zoo_block": (13424673, 13452524)}
rows = []; prof = {}
for f in sorted(glob.glob(os.path.join(d, "*.win2kb.tsv"))):
    W = [(int(l.split("\t")[1]), float(l.split("\t")[2])) for l in open(f)]
    run = os.path.basename(f).split(".")[0]
    base = st.median(v for s, v in W if not (13_350_000 <= s < 13_550_000))
    r = {"run": run, "baseline_depth": round(base, 2)}
    for k, (a, b) in REG.items():
        vals = [v for s, v in W if s + 2000 > a and s < b]
        r[k + "_ratio"] = round(st.mean(vals) / base, 2)
    # empirical null: depth ratio of every 14-window (28-kb) block in the flanks, same size as the zoo block
    fl = [(s, v) for s, v in sorted(W) if not (13_350_000 <= s < 13_550_000)]
    blocks = [st.mean(v for _, v in fl[i:i + 14]) / base for i in range(0, len(fl) - 13)
              if fl[i + 13][0] - fl[i][0] == 26000]
    q = st.quantiles(blocks, n=40)
    r["flank28kb_ratio_2.5pct"], r["flank28kb_ratio_97.5pct"] = round(q[0], 2), round(q[-1], 2)
    r["zoo_block_percentile"] = round(100 * sum(b <= r["zoo_block_ratio"] for b in blocks) / len(blocks), 1)
    r["flank28kb_blocks_ge_1.5"] = round(sum(b >= 1.5 for b in blocks) / len(blocks), 4)
    # P(block ratio <= observed | heterozygous duplication): scale the empirical single-copy null by 1.5
    r["p_het_dup"] = round(sum(1.5 * b <= r["zoo_block_ratio"] for b in blocks) / len(blocks), 4)
    r["p_hom_dup"] = round(sum(2.0 * b <= r["zoo_block_ratio"] for b in blocks) / len(blocks), 4)
    rows.append(r); prof[run] = {s: v / base for s, v in W if 13_400_000 <= s < 13_480_000}
with open(out, "w", encoding="utf-8", newline="\n") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
for r in rows: print(r)
runs = list(prof); starts = sorted(prof[runs[0]])
print("window_start\t" + "\t".join(runs))
for s in starts:
    tag = " <TP53" if s + 2000 > 13425826 and s < 13430173 else (" <block" if s + 2000 > 13424673 and s < 13452524 else "")
    print(f"{s}\t" + "\t".join(f"{prof[r].get(s, float('nan')):.2f}" for r in runs) + tag)
