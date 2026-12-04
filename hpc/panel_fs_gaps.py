"""IN ALLOCATION: are the frameshifts/stops of panel alignments located at assembly gaps?

For every assembly in panel83_list.tsv, take each protein's best miniprot alignment exactly as hpc/panel_parse.py does
(mRNA line with the highest score; first one kept on ties), collect its CDS segments that carry Frameshift>0 or
StopCodon>0, and test whether each such segment, extended by FLANK bp on both sides, overlaps a run of >= 10 N in the
genome. A gap-adjacent segment means the reported frameshift/stop is probably caused by the gap rather than by a base error.
Usage: python3 panel_fs_gaps.py N_WORKERS > panel83_fs_gaps.tsv   (in $SCRATCH/AssemblyGeneLoss/panel68; LIMIT=n for a test)
Output columns: assembly, gene, fs_segments, fs_segments_at_gap, stop_segments, stop_segments_at_gap
(only proteins whose best alignment has at least one frameshift or stop segment).
"""
import collections, csv, gzip, multiprocessing as mp, os, re, sys
FLANK = 10
L = [r for r in csv.reader(open("panel83_list.tsv"), delimiter="\t")][:int(os.environ.get("LIMIT", "100000"))]
def attrs(s): return dict(x.split("=", 1) for x in s.split(";") if "=" in x)
def one(row):
    name = row[2]
    best = {}; cds = collections.defaultdict(list)
    for l in open(f"out83/{name}.gff"):
        c = l.rstrip("\n").split("\t")
        if len(c) < 9: continue
        at = attrs(c[8])
        if c[2] == "mRNA":
            q = at["Target"].split()[0]; sc = float(c[5]) if c[5] != "." else 0
            if q not in best or sc > best[q][0]: best[q] = (sc, at["ID"], c[0])
        elif c[2] == "CDS":
            fs, st = int(at.get("Frameshift", 0)), int(at.get("StopCodon", 0))
            if fs or st: cds[at["Parent"]].append((c[0], int(c[3]), int(c[4]), fs, st))
    segs = {q: cds[mid] for q, (sc, mid, ctg) in best.items() if cds.get(mid)}
    need = {s[0] for v in segs.values() for s in v}
    f = f"genomes83/{name}.fna.gz" if os.path.exists(f"genomes83/{name}.fna.gz") else f"genomes83/{name}.fa"
    seq = {}; cur = None; buf = []
    with (gzip.open if f.endswith(".gz") else open)(f, "rt") as fh:
        for l in fh:
            if l.startswith(">"):
                if cur in need: seq[cur] = "".join(buf)
                cur = l[1:].split()[0]; buf = []
            elif cur in need: buf.append(l.strip())
        if cur in need: seq[cur] = "".join(buf)
    out = []
    for q, v in sorted(segs.items()):
        n = collections.Counter()
        for ctg, s, e, fs, st in v:
            sub = seq.get(ctg, "")[max(0, s - 1 - FLANK):e + FLANK].upper()   # GFF 1-based closed -> 0-based slice
            gap = re.search("N{10,}", sub) is not None
            if fs: n["fs"] += 1; n["fs_gap"] += gap
            if st: n["st"] += 1; n["st_gap"] += gap
        out.append(f"{name}\t{q}\t{n['fs']}\t{n['fs_gap']}\t{n['st']}\t{n['st_gap']}")
    return name, len(need - set(seq)), out
if __name__ == "__main__":
    print("assembly\tgene\tfs_segments\tfs_segments_at_gap\tstop_segments\tstop_segments_at_gap")
    with mp.Pool(int(sys.argv[1])) as p:
        for name, nmiss, out in p.imap_unordered(one, L):
            print(f"{name}\tcontigs_not_found={nmiss}\tproteins={len(out)}", file=sys.stderr, flush=True)
            if out: print("\n".join(out), flush=True)
