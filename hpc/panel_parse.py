"""Per assembly, classify the best miniprot alignment of each panel protein.
  missing   : no alignment, or aligned span < 50% of the protein
  disrupted : coverage >= 80% and at least one frameshift or in-frame stop codon (miniprot Frameshift/StopCodon attributes)
  partial   : 50-80% coverage (may carry frameshifts/stops)
  intact    : coverage >= 80%, no frameshift, no stop
stdout: one row per assembly (counts and fractions); stderr: per-gene table (assembly, gene, class, cov, fs, stop, identity).
Usage: python3 panel_parse.py OUTDIR PANEL_FAA"""
import glob, os, sys
qlen = {}; name = None
for l in open(sys.argv[2]):
    if l.startswith(">"): name = l[1:].strip(); qlen[name] = 0
    else: qlen[name] += len(l.strip())
print("assembly\tn_proteins\tintact\tdisrupted\tpartial\tmissing\tfrac_disrupted\tfrac_missing\tframeshifts_total\tstops_total")
sys.stderr.write("assembly\tgene\tclass\tcoverage\tframeshifts\tstops\tidentity\tlocus\n")
for f in sorted(glob.glob(os.path.join(sys.argv[1], "*.gff"))):
    a = os.path.basename(f)[:-4]; best = {}
    for l in open(f):
        c = l.rstrip("\n").split("\t")
        if len(c) < 9 or c[2] != "mRNA": continue
        at = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
        t = at["Target"].split(); q = t[0]; cov = (int(t[2]) - int(t[1]) + 1) / qlen.get(q, 1)
        h = dict(cov=cov, fs=int(at.get("Frameshift", 0)), st=int(at.get("StopCodon", 0)), ident=float(at.get("Identity", 0)),
                 score=float(c[5]) if c[5] != "." else 0, locus=f"{c[0]}:{c[3]}-{c[4]}")
        if q not in best or h["score"] > best[q]["score"]: best[q] = h
    n = dict(intact=0, disrupted=0, partial=0, missing=0); fs = st = 0
    for q in qlen:
        h = best.get(q)
        if not h or h["cov"] < 0.5: k = "missing"
        elif h["cov"] >= 0.8 and (h["fs"] or h["st"]): k = "disrupted"
        elif h["cov"] >= 0.8: k = "intact"
        else: k = "partial"
        n[k] += 1
        if h: fs += h["fs"]; st += h["st"]
        sys.stderr.write(f"{a}\t{q}\t{k}\t{h['cov']:.3f}\t{h['fs']}\t{h['st']}\t{h['ident']:.3f}\t{h['locus']}\n" if h else f"{a}\t{q}\tmissing\t0\t0\t0\t0\t\n")
    tot = len(qlen)
    print(f"{a}\t{tot}\t{n['intact']}\t{n['disrupted']}\t{n['partial']}\t{n['missing']}\t{n['disrupted']/tot:.4f}\t{n['missing']/tot:.4f}\t{fs}\t{st}")
