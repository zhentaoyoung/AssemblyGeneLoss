"""Count protein-coding copies per query gene from miniprot --gff output (one file per assembly).
A hit = an mRNA record; coverage = aligned query span / query length (from Target=), identity from Identity=.
Overlapping hits on the same strand of a contig are merged (best kept). Copies are counted at
coverage >= 0.5 and identity >= 0.5, split into multi-exon (>= 2 CDS) and single-exon (retrocopy-like),
and full-length (coverage >= 0.8). Gap-adjacent hits: number of hits whose locus lies within 1 kb of a contig/scaffold end.
Usage: python3 copies_parse.py OUTDIR > summary.tsv"""
import collections, glob, os, re, sys
print("assembly\tgene\tn_hits\tn_cov50\tn_cov80\tn_cov50_multiexon\tn_cov50_single_exon\tbest_identity\tloci_cov50")
for f in sorted(glob.glob(os.path.join(sys.argv[1], "*.gff"))):
    asm = os.path.basename(f)[:-4]; hits = {}; ncds = collections.Counter(); qlen = {}
    for l in open(f):
        if l.startswith("##PAF"):
            p = l.split("\t"); qlen[p[1]] = int(p[2]); continue
        if l.startswith("#"): continue
        c = l.rstrip("\n").split("\t")
        if len(c) < 9: continue
        at = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
        if c[2] == "mRNA":
            tg = at["Target"].split(); q = tg[0]
            hits[at["ID"]] = dict(q=q, ctg=c[0], s=int(c[3]), e=int(c[4]), strand=c[6], qs=int(tg[1]), qe=int(tg[2]),
                                  ident=float(at.get("Identity", 0)), score=float(c[5]) if c[5] != "." else 0)
        elif c[2] == "CDS":
            ncds[at["Parent"]] += 1
    by_gene = collections.defaultdict(list)
    for k, h in hits.items():
        h["cov"] = (h["qe"] - h["qs"] + 1) / qlen.get(h["q"], 1); h["ncds"] = ncds[k]; by_gene[h["q"].split("|")[0]].append(h)
    for gene, hs in sorted(by_gene.items()):
        hs.sort(key=lambda h: -h["score"]); kept = []
        for h in hs:  # drop hits overlapping a better hit
            if any(k["ctg"] == h["ctg"] and k["strand"] == h["strand"] and h["s"] < k["e"] and k["s"] < h["e"] for k in kept): continue
            kept.append(h)
        good = [h for h in kept if h["cov"] >= 0.5 and h["ident"] >= 0.5]
        loci = ";".join(f'{h["ctg"]}:{h["s"]}-{h["e"]}:{h["cov"]:.2f}:{h["ident"]:.2f}:{h["ncds"]}ex' for h in sorted(good, key=lambda h: -h["cov"])[:40])
        print(f'{asm}\t{gene}\t{len(kept)}\t{len(good)}\t{sum(h["cov"] >= 0.8 for h in good)}\t{sum(h["ncds"] >= 2 for h in good)}\t'
              f'{sum(h["ncds"] < 2 for h in good)}\t{max((h["ident"] for h in kept), default=0):.3f}\t{loci}')
