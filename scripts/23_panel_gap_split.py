"""Split panel 'disrupted' (frameshift/stop) calls by whether they are caused by assembly gaps.

miniprot aligns across runs of N inside a scaffold; a gap whose length is not a multiple of 3 then appears as a
frameshift. Two definitions:
- segment level (preferred; DERIVED_V2/panel83_fs_gaps.tsv from hpc/panel_fs_gaps.py): a disrupted call is
  gap-caused when EVERY CDS segment carrying a frameshift or stop lies within 10 bp of a run of >= 10 N; otherwise it
  is gap-free (at least one frameshift/stop away from any gap, i.e. a likely base error or a real disruption).
- locus level (fallback; DERIVED_V2/panel83_gaps.tsv from hpc/panel_gaps.py): the aligned span (introns included)
  contains a run of >= 10 N anywhere.
Usage: python 23_panel_gap_split.py DERIVED_V2
Outputs: DERIVED_V2/panel83_gapsplit.tsv: assembly, n, frac_dis_nogap, frac_dis_gap, frac_intact_gap, frac_any_gap,
         definition (fractions of all panel proteins; frac_any_gap and frac_intact_gap are always locus level).
         DERIVED_V2/panel83_dis_gapclass.tsv: assembly, gene, gap_caused (0/1) for every disrupted call (used by 21).
Prints old/new medians if panel_old_new.tsv exists.
"""
import collections, csv, os, statistics as st, sys
der = sys.argv[1]
rd = lambda f: csv.DictReader(open(os.path.join(der, f), encoding="utf-8"), delimiter="\t")
G = {(r["assembly"], r["gene"]): int(r["gap_runs"]) for r in rd("panel83_gaps.tsv")}
seg_file = os.path.join(der, "panel83_fs_gaps.tsv")
SEG = None
if os.path.exists(seg_file):
    SEG = {}
    for r in rd("panel83_fs_gaps.tsv"):
        fs, fg, s_, sg = (int(r[k]) for k in ("fs_segments", "fs_segments_at_gap", "stop_segments", "stop_segments_at_gap"))
        SEG[(r["assembly"], r["gene"])] = (fs + s_ > 0) and fg == fs and sg == s_
definition = "segment" if SEG is not None else "locus"
C = collections.defaultdict(collections.Counter); cls = []; nodata = 0
for r in rd("panel83_per_gene.tsv"):
    a, g = r["assembly"], r["gene"]; locus_gap = G.get((a, g), 0) > 0; C[a]["n"] += 1
    if r["class"] == "disrupted":
        if SEG is not None:
            if (a, g) not in SEG: nodata += 1
            gc = SEG.get((a, g), False)
        else: gc = locus_gap
        C[a]["dis_gap" if gc else "dis_nogap"] += 1; cls.append((a, g, int(gc)))
    if r["class"] == "intact" and locus_gap: C[a]["intact_gap"] += 1
    if locus_gap: C[a]["any_gap"] += 1
with open(os.path.join(der, "panel83_gapsplit.tsv"), "w", encoding="utf-8", newline="\n") as f:
    f.write("assembly\tn\tfrac_dis_nogap\tfrac_dis_gap\tfrac_intact_gap\tfrac_any_gap\tdefinition\n")
    for a, c in sorted(C.items()):
        f.write(f"{a}\t{c['n']}\t{c['dis_nogap']/c['n']:.4f}\t{c['dis_gap']/c['n']:.4f}\t{c['intact_gap']/c['n']:.4f}\t{c['any_gap']/c['n']:.4f}\t{definition}\n")
with open(os.path.join(der, "panel83_dis_gapclass.tsv"), "w", encoding="utf-8", newline="\n") as f:
    f.write("assembly\tgene\tgap_caused\n"); f.writelines(f"{a}\t{g}\t{x}\n" for a, g, x in cls)
print(f"definition: {definition}; assemblies {len(C)}; disrupted calls without segment data: {nodata}")
po = os.path.join(der, "panel_old_new.tsv")
if os.path.exists(po):
    P = list(csv.DictReader(open(po, encoding="utf-8"), delimiter="\t"))
    for k in ("dis_nogap", "dis_gap", "any_gap"):
        o = [C[p["old_assembly"]][k] / C[p["old_assembly"]]["n"] for p in P]; n = [C[p["new_assembly"]][k] / C[p["new_assembly"]]["n"] for p in P]
        print(f"{k:10s} old median {st.median(o):.4f}  new median {st.median(n):.4f}  old>new {sum(x > y for x, y in zip(o, n))} old<new {sum(x < y for x, y in zip(o, n))}")
    tot = sum(C[p["old_assembly"]]["dis_gap"] + C[p["old_assembly"]]["dis_nogap"] for p in P)
    print(f"old assemblies: share of disrupted calls that are gap-caused ({definition} level) {sum(C[p['old_assembly']]['dis_gap'] for p in P)/tot:.3f}")
