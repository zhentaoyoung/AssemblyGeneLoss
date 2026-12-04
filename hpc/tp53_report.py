"""Summarise read alignments over a region: per alignment, reference span, query span, read length, SA tag.
Usage: samtools view BAM REGION | python3 tp53_report.py"""
import re, sys
print("qname\tflag\tref\tref_start\tref_end\tmapq\tread_len\tq_start\tq_end\tSA")
for l in sys.stdin:
    f = l.rstrip("\n").split("\t"); flag = int(f[1]); pos = int(f[3]); cig = re.findall(r"(\d+)([MIDNSHP=X])", f[5])
    ref = sum(int(n) for n, o in cig if o in "MDN=X"); q = sum(int(n) for n, o in cig if o in "MIS=X")
    lead = int(cig[0][0]) if cig and cig[0][1] in "SH" else 0; tail = int(cig[-1][0]) if cig and cig[-1][1] in "SH" else 0
    alen = sum(int(n) for n, o in cig if o in "MI=X"); rl = lead + alen + tail
    qs, qe = (lead, lead + alen) if not flag & 16 else (tail, tail + alen)
    sa = next((x[5:] for x in f[11:] if x.startswith("SA:Z:")), "")
    print(f"{f[0]}\t{flag}\t{f[2]}\t{pos}\t{pos+ref}\t{f[4]}\t{rl}\t{qs}\t{qe}\t{sa[:300]}")
