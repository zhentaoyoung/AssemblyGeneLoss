"""Build a panel of conserved single-copy genes and fetch their human canonical protein sequences (UniProt).

Usage: python 15a_conserved_panel.py DERIVED_DIR OUT_FAA [N=1500]
Genes: status FI or I and orthology one2one in >= 60 of the 68 NEW assemblies of the TOGA2 batch
(DERIVED_DIR/toga2_batch/*.genes.tsv); N sampled with random.Random(1), plus POLM (orca check).
Proteins: UniProt reviewed human entry for the exact gene symbol (canonical isoform), fetched in batches.
The panel used in the paper is FROZEN as hpc/conserved_panel.faa (1,487 proteins): it was drawn on 2026-12-01 from the 68
v1 new-assembly tables (derived/toga2_batch; 14,741 eligible genes). Re-running this script on another set of tables (e.g. the
83 files now in derived_v2/toga2_batch) draws a different panel; use the frozen FASTA instead.
"""
import collections, csv, glob, os, random, sys, time, urllib.parse, urllib.request

der, out = sys.argv[1], sys.argv[2]; N = int(sys.argv[3]) if len(sys.argv) > 3 else 1500
cnt = collections.Counter(); nsp = 0
for f in glob.glob(os.path.join(der, "toga2_batch", "*.genes.tsv")):
    nsp += 1
    for r in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"):
        if r["symbol"] and r["status_new"] in ("FI", "I") and r["orthology_new"] == "one2one": cnt[r["symbol"]] += 1
cons = sorted(g for g, c in cnt.items() if c >= 60 and g.replace("-", "").isalnum())
genes = sorted(random.Random(1).sample(cons, min(N, len(cons)))) + ["POLM"]
print(f"{nsp} species; {len(cons)} conserved genes; sampled {len(genes) - 1} + POLM")

seqs = {}
for i in range(0, len(genes), 100):
    chunk = genes[i:i + 100]
    q = "(" + " OR ".join(f"gene_exact:{g}" for g in chunk) + ") AND organism_id:9606 AND reviewed:true"
    url = "https://rest.uniprot.org/uniprotkb/stream?" + urllib.parse.urlencode({"query": q, "format": "fasta"})
    for a in range(3):
        try: txt = urllib.request.urlopen(url, timeout=120).read().decode(); break
        except Exception as e: print("retry", e); time.sleep(10)
    for rec in txt.split(">")[1:]:
        head, *sq = rec.split("\n"); gn = [x[3:] for x in head.split() if x.startswith("GN=")]
        if gn and gn[0] in chunk and gn[0] not in seqs: seqs[gn[0]] = "".join(sq)
with open(out, "w") as f:
    for g in genes:
        if g in seqs: f.write(f">{g}\n{seqs[g]}\n")
print("proteins written:", len(seqs), "missing:", [g for g in genes if g not in seqs][:20])
