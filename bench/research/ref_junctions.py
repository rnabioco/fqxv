"""Splice-junction windows from a GTF and a genome: junctions.py genome.fa anno.gtf flank out.fa

Every annotated junction is written once, with `flank` bases of the transcript on both sides;
windows of a transcript that touch are joined. Deterministic, in GTF order."""
import sys, re
fa, gtf, flank, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
want = {f"chr{c}" for c in [*range(1, 23), "X", "Y", "M"]}
g, name, parts = {}, None, []
for line in open(fa):
    if line[0] == ">":
        if name in want: g[name] = "".join(parts).upper()
        name, parts = line[1:].split()[0], []
    elif name in want: parts.append(line.strip())
if name in want: g[name] = "".join(parts).upper()
seen, stats = set(), [0, 0, 0]
def emit(chrom, exons, o):
    exons.sort()
    if len(exons) < 2 or chrom not in g: return
    stats[0] += 1
    at, win = 0, []
    for (a, b), (c, d) in zip(exons, exons[1:]):
        at += b - a + 1
        k = (chrom, b, c)
        if k in seen: continue
        seen.add(k)
        lo, hi = at - flank, at + flank
        if win and lo <= win[-1][1]: win[-1][1] = hi
        else: win.append([lo, hi])
    if not win: return
    s = "".join(g[chrom][a - 1:b] for a, b in exons)
    for lo, hi in win:
        stats[1] += 1; w = s[max(lo, 0):hi]; stats[2] += len(w)
        o.write(f">j{stats[1]}\n{w}\n")
tid, chrom, exons = None, None, []
rx = re.compile(r'transcript_id "([^"]+)"')
with open(out, "w") as o:
    for line in open(gtf):
        if line[0] == "#": continue
        f = line.split("\t", 8)
        if f[2] != "exon": continue
        t = rx.search(f[8]).group(1)
        if (t, f[0]) != (tid, chrom):
            if tid: emit(chrom, exons, o)
            tid, chrom, exons = t, f[0], []
        exons.append((int(f[3]), int(f[4])))
    emit(chrom, exons, o)
print("transcripts", stats[0], "junctions", len(seen), "windows", stats[1], "bases", stats[2])
