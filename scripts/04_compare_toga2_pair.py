"""Compare TOGA2 gene-loss and orthology calls between an old and a new assembly of one species.

Usage: python 04_compare_toga2_pair.py OLD_DIR NEW_DIR OUT_PREFIX [GENE_SYMBOL ...]
OLD_DIR / NEW_DIR: TOGA2 output folders (same reference) holding loss_summary.tsv and orthology_classification.tsv,
                   downloaded from genome.senckenberg.de/download/TOGA2/TOGA2/<reference>/<assembly>/
Writes OUT_PREFIX.status_matrix.tsv, OUT_PREFIX.genes.tsv, OUT_PREFIX.summary.json; prints the requested genes.

Gene status codes (TOGA2): FI fully intact, I intact, PI partially intact, M missing, PM partially missing,
UL uncertain loss, L lost, PG paralogous/processed pseudogene projections, N no orthologous chain.
"Lost" in the summary = L; "loss-like" = L or UL. Multicopy = one2many/many2many; single = one2one/many2one;
zero = one2zero or no orthology row (counted separately). asym_norm = (old->intact - new->intact) / their sum.
"""
import collections, csv, json, sys

old_dir, new_dir, out = sys.argv[1], sys.argv[2], sys.argv[3]
want = set(sys.argv[4:])

def load(d):
    gene_status, sym = {}, {}
    for r in csv.DictReader(open(f"{d}/loss_summary.tsv", encoding="utf-8"), delimiter="\t"):
        if r["level"] == "GENE": gene_status[r["entry"]] = r["status"]
    orth = collections.defaultdict(set); qgenes = collections.defaultdict(set)
    for r in csv.DictReader(open(f"{d}/orthology_classification.tsv", encoding="utf-8"), delimiter="\t"):
        g = r["t_gene"]; orth[g].add(r["orthology_class"])
        parts = r["t_transcript"].split("#")
        if len(parts) > 1: sym.setdefault(g, parts[1])
        if r["q_gene"] not in ("None", ""): qgenes[g].add(r["q_gene"])
    return gene_status, {g: ",".join(sorted(v)) for g, v in orth.items()}, {g: len(v) for g, v in qgenes.items()}, sym

so, oo, qo, symo = load(old_dir)
sn, on, qn, symn = load(new_dir)
sym = {**symo, **symn}
genes = sorted(set(so) | set(sn))

M = collections.Counter((so.get(g, "absent"), sn.get(g, "absent")) for g in genes)
states = sorted({a for a, _ in M} | {b for _, b in M})
with open(out + ".status_matrix.tsv", "w", encoding="utf-8", newline="\n") as f:
    f.write("old\\new\t" + "\t".join(states) + "\n")
    for a in states: f.write(a + "\t" + "\t".join(str(M[(a, b)]) for b in states) + "\n")

with open(out + ".genes.tsv", "w", encoding="utf-8", newline="\n") as f:
    f.write("ref_gene\tsymbol\tstatus_old\tstatus_new\torthology_old\torthology_new\tn_query_genes_old\tn_query_genes_new\n")
    for g in genes:
        f.write(f"{g}\t{sym.get(g,'')}\t{so.get(g,'absent')}\t{sn.get(g,'absent')}\t{oo.get(g,'')}\t{on.get(g,'')}\t{qo.get(g,0)}\t{qn.get(g,0)}\n")

lost_old = {g for g in genes if so.get(g) == "L"}; lost_new = {g for g in genes if sn.get(g) == "L"}
ll = lambda s, g: s.get(g) in ("L", "UL")
intact = ("FI", "I")
many = lambda o, g: "one2many" in o.get(g, "") or "many2many" in o.get(g, "")
# single = exactly one orthologous copy; zero-copy (one2zero / no orthology row) is NOT single
single = lambda o, g: o.get(g, "") in ("one2one", "many2one")
zero = lambda o, g: o.get(g, "") in ("", "one2zero")
summ = {
    "genes_compared": len(genes),
    "status_old": dict(collections.Counter(so.values())), "status_new": dict(collections.Counter(sn.values())),
    "lost_old": len(lost_old), "lost_new": len(lost_new), "lost_both": len(lost_old & lost_new),
    "lost_old_intact_new": sum(sn.get(g) in intact for g in lost_old),
    "losslike_old": sum(ll(so, g) for g in genes), "losslike_new": sum(ll(sn, g) for g in genes),
    "losslike_old_intact_new": sum(ll(so, g) and sn.get(g) in intact for g in genes),
    "losslike_new_intact_old": sum(ll(sn, g) and so.get(g) in intact for g in genes),
    "missing_old": sum(so.get(g) in ("M", "PM") for g in genes), "missing_new": sum(sn.get(g) in ("M", "PM") for g in genes),
    "multicopy_old": sum(many(oo, g) for g in genes), "multicopy_new": sum(many(on, g) for g in genes),
    "multicopy_old_single_new": sum(many(oo, g) and single(on, g) for g in genes),
    "multicopy_new_single_old": sum(many(on, g) and single(oo, g) for g in genes),
    "multicopy_old_zero_new": sum(many(oo, g) and zero(on, g) for g in genes),
    "multicopy_new_zero_old": sum(many(on, g) and zero(oo, g) for g in genes),
}
# NaN instead of 0 when there are no old losses
summ["fraction_old_losses_intact_in_new"] = round(summ["lost_old_intact_new"] / summ["lost_old"], 3) if summ["lost_old"] else float("nan")
# normalised asymmetry in [-1, 1]
a_, b_ = summ["losslike_old_intact_new"], summ["losslike_new_intact_old"]
summ["asym_norm"] = round((a_ - b_) / (a_ + b_), 4) if a_ + b_ else float("nan")
json.dump(summ, open(out + ".summary.json", "w"), indent=1)
print(json.dumps(summ, indent=1))
if want:
    for g in genes:
        if sym.get(g) in want:
            print(f"{sym[g]}\t{g}\told={so.get(g,'absent')} {oo.get(g,'')} n={qo.get(g,0)}\tnew={sn.get(g,'absent')} {on.get(g,'')} n={qn.get(g,0)}")
