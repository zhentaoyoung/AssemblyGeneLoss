"""IN ALLOCATION: does each panel alignment span an assembly gap?
For every assembly in panel83_list.tsv, read the genome (genomes83/<name>.fna.gz or .fa) keeping only sequences that
carry a panel locus, and record for each protein's best alignment (panel83_per_gene.tsv 'locus') the number of N runs
>= 10 bp and the N bases inside the aligned span. Also checks that the FASTA headers name the expected species.
Also records the length of the sequence (scaffold) carrying the locus and the distance from the aligned span to the
nearer end of that sequence, to test whether short (truncated) alignments sit at scaffold ends.
GFF loci are 1-based closed; the span is seq[start-1:end] (off-by-one).
Usage: python3 panel_gaps.py N_WORKERS > panel83_gaps.tsv   (run in $SCRATCH/AssemblyGeneLoss/panel68; LIMIT=n for a test)
Output columns: assembly, gene, gap_runs, n_bases, seq_len, dist_end (stdout); species-check line and the number of locus
sequences not found in the genome on stderr.
"""
import collections, csv, gzip, multiprocessing as mp, os, re, sys
L = [r for r in csv.reader(open("panel83_list.tsv"), delimiter="\t")][:int(os.environ.get("LIMIT", "100000"))]
loci = collections.defaultdict(list)
for r in csv.DictReader(open("panel83_per_gene.tsv"), delimiter="\t"):
    if r["locus"]:
        m = re.match(r"(.+):(\d+)-(\d+)$", r["locus"]); loci[r["assembly"]].append((r["gene"], m.group(1), int(m.group(2)), int(m.group(3))))
def one(row):
    sp, tag, name, src = row[:4]
    f = f"genomes83/{name}.fna.gz" if os.path.exists(f"genomes83/{name}.fna.gz") else f"genomes83/{name}.fa"
    need = {c for _, c, _, _ in loci[name]}; seq = {}; cur = None; buf = []; first = None
    op = gzip.open if f.endswith(".gz") else open
    with op(f, "rt") as fh:
        for l in fh:
            if l.startswith(">"):
                if first is None: first = l.strip()
                if cur in need: seq[cur] = "".join(buf)
                cur = l[1:].split()[0]; buf = []
            elif cur in need: buf.append(l.strip())
        if cur in need: seq[cur] = "".join(buf)
    genus, species = sp.split("_")[:2]
    chk = "ok" if src == "2bit" or (genus in first and species in first) else "SPECIES_MISMATCH"
    out = []
    for g, c, s, e in loci[name]:
        q = seq.get(c, ""); sub = q[s - 1:e].upper(); n = len(q)
        out.append(f"{name}\t{g}\t{len(re.findall('N{10,}', sub))}\t{sub.count('N')}\t{n}\t{min(s - 1, n - e) if n else -1}")
    return name, chk, f"{first[:90]}\tloci_seqs_not_found={len(need - set(seq))}", out
if __name__ == "__main__":
    print("assembly\tgene\tgap_runs\tn_bases\tseq_len\tdist_end")
    with mp.Pool(int(sys.argv[1])) as p:
        for name, chk, first, out in p.imap_unordered(one, L):
            print(f"{chk}\t{name}\t{first}", file=sys.stderr, flush=True); print("\n".join(out), flush=True)
