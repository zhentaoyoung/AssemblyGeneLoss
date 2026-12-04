"""Classify minimap2 splice-mode hits of parent CDS (PAF with cg:Z) into parent-like and retrocopy-like loci.
Per hit: coverage = aligned query span / query length; identity = matches / alignment length (PAF cols 10/11);
introns = CIGAR N operations >= 30 bp. Hits overlapping a better hit on the same contig (either strand; strand is not checked) are dropped.
Retrocopy-like = 0 introns and coverage >= 0.5; binned by identity: >=0.98, 0.95-0.98, 0.80-0.95 (below 0.80 ignored).
Output (stdout): species, assembly(old/new), gene, n_retro_98, n_retro_95_98, n_retro_80_95, n_multiexon_hits.
Usage: python3 retro_parse.py OUTDIR"""
import collections, glob, os, re, sys
print("species\tassembly\tgene\tn_retro_98\tn_retro_95_98\tn_retro_80_95\tn_multiexon_hits")
for f in sorted(glob.glob(os.path.join(sys.argv[1], "*.paf"))):
    sp, tag = os.path.basename(f)[:-4].split(".")
    hits = collections.defaultdict(list)
    for l in open(f):
        c = l.rstrip("\n").split("\t")
        if len(c) < 12: continue
        cg = next((x[5:] for x in c[12:] if x.startswith("cg:Z:")), "")
        introns = sum(1 for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cg) if op == "N" and int(n) >= 30)
        h = dict(ctg=c[5], s=int(c[7]), e=int(c[8]), strand=c[4], cov=(int(c[3]) - int(c[2])) / int(c[1]),
                 ident=int(c[9]) / max(int(c[10]), 1), introns=introns, score=int(c[9]))
        hits[c[0]].append(h)
    for gene, hs in sorted(hits.items()):
        hs.sort(key=lambda h: -h["score"]); kept = []
        for h in hs:
            if any(k["ctg"] == h["ctg"] and h["s"] < k["e"] and k["s"] < h["e"] for k in kept): continue
            kept.append(h)
        r = [h for h in kept if h["introns"] == 0 and h["cov"] >= 0.5]
        b98 = sum(h["ident"] >= 0.98 for h in r); b95 = sum(0.95 <= h["ident"] < 0.98 for h in r); b80 = sum(0.80 <= h["ident"] < 0.95 for h in r)
        print(f"{sp}\t{tag}\t{gene}\t{b98}\t{b95}\t{b80}\t{sum(h['introns'] > 0 for h in kept)}")
