"""Sensitivity of the false-loss fraction to error-prone contiguous assemblies.

Usage: python 27_sensitivity_noisy_longread.py DERIVED_V2 [THRESHOLD=0.15]
Inputs : DERIVED_V2/toga2_batch_table_matched.tsv (06), DERIVED_V2/panel_old_new.tsv (20)
Output : DERIVED_V2/sensitivity_noisy_longread.tsv and a printed summary.
Pairs whose contiguous assembly has a panel frameshift-or-stop fraction above THRESHOLD (default 15%, i.e. about four
times the median) are excluded; the excluded species are listed, together with whether they are also among the pairs
excluded by script 06 because TOGA2 reports more inactivating mutations in the contiguous assembly.
"""
import csv, os, statistics as st, sys
der = sys.argv[1]; thr = float(sys.argv[2]) if len(sys.argv) > 2 else 0.15
rd = lambda f: list(csv.DictReader(open(os.path.join(der, f), encoding="utf-8"), delimiter="\t"))
b = rd("toga2_batch_table_matched.tsv"); p = {r["species"]: float(r["new_pdis"]) for r in rd("panel_old_new.tsv")}
out = sorted(r["species"] for r in b if p[r["species"]] > thr)
worse = {r["species"] for r in b if float(r["new_anc_inact"]) > float(r["old_anc_inact"])}
k = [r for r in b if r["species"] not in out]
res = {"threshold": thr, "excluded": "; ".join(out), "n_excluded": len(out), "all_in_new_worse_exclusion": all(s in worse for s in out),
       "n_kept": len(k), "median_frac": round(st.median(float(r["frac"]) for r in k), 4),
       "pooled_frac": round(sum(int(r["lost_old_intact_new"]) for r in k) / sum(int(r["lost_old"]) for r in k), 4),
       "species_asym_positive": sum(float(r["asym"]) > 0 for r in k)}
with open(os.path.join(der, "sensitivity_noisy_longread.tsv"), "w", encoding="utf-8", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(res), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerow(res)
print(res)
