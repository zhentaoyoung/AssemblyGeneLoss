"""Inject random 1-bp indels into a FASTA at a fixed per-base rate (known-answer simulation).
Usage: python3 sim_mutate.py IN_FA OUT_FA RATE SEED
Each base independently gets an indel with probability RATE (half insertions of a random base, half deletions).
Positions are drawn with geometric gaps per sequence. Prints the number of indels written."""
import math, random, sys
inp, outp, rate, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]); rnd = random.Random(seed)
def gap(): return int(math.log(1 - rnd.random()) / math.log(1 - rate)) + 1
n = 0
def flush(name, seq, out):
    global n
    if name is None: return
    s = "".join(seq); res = []; i = 0; nxt = gap() - 1
    while nxt < len(s):
        res.append(s[i:nxt])
        if rnd.random() < 0.5: res.append(rnd.choice("ACGT")); res.append(s[nxt])   # insertion before base nxt
        # else deletion: skip base nxt
        n += 1; i = nxt + 1; nxt = i + gap() - 1
    res.append(s[i:]); t = "".join(res)
    out.write(name)
    for k in range(0, len(t), 80): out.write(t[k:k + 80] + "\n")
with open(inp) as f, open(outp, "w") as out:
    name = None; seq = []
    for line in f:
        if line.startswith(">"): flush(name, seq, out); name, seq = line, []
        else: seq.append(line.strip())
    flush(name, seq, out)
print("indels", n)
