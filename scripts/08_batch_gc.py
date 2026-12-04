"""Run 07_gc_false_loss.py for every species in the TOGA2 batch (new-assembly CDS from TOGA2 nucleotide.fa.gz).

Usage: python 08_batch_gc.py RAW_DIR DERIVED_DIR [MODE]
With MODE (matched|poorest) reads toga2_batch_summary_<MODE>.tsv / toga2_batch_<MODE>/ and writes *_<MODE> outputs.
Downloads RAW_DIR/toga2/hg38/<new assembly dir>/nucleotide.fa.gz if missing (~35 MB each),
writes DERIVED_DIR/toga2_batch_gc/<species>.gc.json and DERIVED_DIR/toga2_batch_gc_summary.tsv.
AUC = P(GC3 of a false-loss gene > GC3 of a both-intact gene); 0.5 = no GC bias.
"""
import csv, json, os, statistics as st, subprocess, sys, urllib.request

raw, der = sys.argv[1], sys.argv[2]
mode = sys.argv[3] if len(sys.argv) > 3 else ""; sfx = f"_{mode}" if mode else ""
here = os.path.dirname(os.path.abspath(__file__))
T = {t["Assembly name"]: t["Directory Name"] for t in csv.DictReader(open(os.path.join(raw, "toga2", "assemblies_and_species.tsv"), encoding="utf-8"), delimiter="\t")}
R = list(csv.DictReader(open(os.path.join(der, f"toga2_batch_summary{sfx}.tsv"), encoding="utf-8"), delimiter="\t"))
os.makedirs(os.path.join(der, f"toga2_batch_gc{sfx}"), exist_ok=True)
rows = []
for r in R:
    d = T[r["new_assembly"]]; fa = os.path.join(raw, "toga2", "hg38", d, "nucleotide.fa.gz")
    if not (os.path.exists(fa) and os.path.getsize(fa) > 1e6):
        req = urllib.request.Request(f"https://genome.senckenberg.de/download/TOGA2/TOGA2/reference_human_hg38/{d}/nucleotide.fa.gz", headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=900) as u, open(fa + ".part", "wb") as w: w.write(u.read())
        os.replace(fa + ".part", fa)
    sp = r["species"].replace(" ", "_"); out = os.path.join(der, f"toga2_batch_gc{sfx}", sp + ".gc.json")
    subprocess.run([sys.executable, "-I", "-X", "utf8", os.path.join(here, "07_gc_false_loss.py"),
                    os.path.join(der, f"toga2_batch{sfx}", sp + ".genes.tsv"), os.path.dirname(fa), out], check=True, stdout=subprocess.DEVNULL)
    g = json.load(open(out))
    rows.append((r["species"], g["false_loss"]["n"], g["false_loss"]["median_gc3"], g["both_intact"]["median_gc3"], g["false_loss_vs_both_intact_gc3"]["auc"]))
    print(rows[-1], flush=True)
with open(os.path.join(der, f"toga2_batch_gc_summary{sfx}.tsv"), "w", encoding="utf-8", newline="\n") as f:
    f.write("species\tn_false_loss\tmedian_gc3_false_loss\tmedian_gc3_both_intact\tauc_gc3\n")
    for x in rows: f.write("\t".join(map(str, x)) + "\n")
a = [x[4] for x in rows]
print("species", len(rows), "median AUC", st.median(a), "AUC>0.5:", sum(v > 0.5 for v in a))
