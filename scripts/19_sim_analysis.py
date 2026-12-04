"""Known-answer check: do injected 1-bp indels produce the expected rate of 'disrupted' panel proteins?

Usage: python 19_sim_analysis.py SIM_DIR PANEL_FAA
Input : SIM_DIR/sim_per_gene.tsv (hpc/sim_run.sh: miniprot panel on HLmyoLuc2 at indel rates 0, 2e-5, 1e-4 per base),
        PANEL_FAA (hpc/conserved_panel.faa; protein length L -> CDS length 3L)
Output: SIM_DIR/sim_by_length.tsv, printed summary.
Among proteins 'intact' in the unmutated genome (rate0), the expected probability of becoming 'disrupted'
(frameshift or stop within an alignment covering >= 80%) is 1 - exp(-rate * 3L): every 1-bp indel inside the CDS
shifts the frame. Observed and expected are compared overall and in CDS-length quintiles. Proteins that become
'missing'/'partial' are reported separately (indels can break the alignment instead of producing a called frameshift).
"""
import collections, csv, math, os, sys

sd, faa = sys.argv[1], sys.argv[2]
L = {}; name = None
for l in open(faa):
    if l.startswith(">"): name = l[1:].strip(); L[name] = 0
    else: L[name] += len(l.strip())
C = collections.defaultdict(dict)
for r in csv.DictReader(open(os.path.join(sd, "sim_per_gene.tsv"), encoding="utf-8"), delimiter="\t"): C[r["assembly"]][r["gene"]] = r["class"]
base = C["rate0"]; intact = sorted(g for g, c in base.items() if c == "intact")
rows = []
for a, rate in (("rate2e-5", 2e-5), ("rate1e-4", 1e-4)):
    m = C[a]; gs = sorted(intact, key=lambda g: L[g]); q = len(gs) // 5
    for k in range(5):
        sub = gs[k * q:(k + 1) * q] if k < 4 else gs[4 * q:]
        obs = sum(m.get(g) == "disrupted" for g in sub) / len(sub)
        lost = sum(m.get(g) in ("missing", "partial") for g in sub) / len(sub)
        exp = sum(1 - math.exp(-rate * 3 * L[g]) for g in sub) / len(sub)
        rows.append({"assembly": a, "rate": rate, "length_quintile": k + 1, "n": len(sub), "median_cds_nt": 3 * L[sub[len(sub) // 2]],
                     "observed_disrupted": round(obs, 4), "expected_disrupted": round(exp, 4), "became_missing_or_partial": round(lost, 4)})
    obs = sum(m.get(g) == "disrupted" for g in intact) / len(intact)
    exp = sum(1 - math.exp(-rate * 3 * L[g]) for g in intact) / len(intact)
    rows.append({"assembly": a, "rate": rate, "length_quintile": "all", "n": len(intact), "median_cds_nt": "",
                 "observed_disrupted": round(obs, 4), "expected_disrupted": round(exp, 4),
                 "became_missing_or_partial": round(sum(m.get(g) in ("missing", "partial") for g in intact) / len(intact), 4)})
with open(os.path.join(sd, "sim_by_length.tsv"), "w", encoding="utf-8", newline="\n") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
print(f"proteins intact in unmutated genome: {len(intact)} of {len(base)}")
for r in rows: print(r)
