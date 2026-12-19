#!/usr/bin/env python3
# 11_align_and_stats.py  118 尾 + 12 外类群比对（投影法），并算 Cytb p 距离统计
import os, itertools
from collections import defaultdict

W = os.path.expanduser("~/chiyanzunchuli/genomic/38_cytb_tree")
FA118 = os.path.join(W, "data/cytb_tree/cytb118.fa")
OG = os.path.join(W, "data/cytb_ref/outgroups.fa")
REF1140 = os.path.join(W, "data/cytb_ref1140.fa")
OUT = os.path.join(W, "data/cytb_tree")
POP = os.path.expanduser("~/chiyanzunchuli/genomic/12.多样性与分化/inputs/pop_basin.txt")

def read_fa(p):
    d, name, buf = [], None, []
    for line in open(p):
        line = line.strip()
        if line.startswith('>'):
            if name: d.append((name, ''.join(buf).upper()))
            name, buf = line[1:], []
        elif line:
            buf.append(line)
    if name: d.append((name, ''.join(buf).upper()))
    return d

recs = read_fa(FA118)
_, backbone = read_fa(REF1140)[0]
print("samples:", len(recs), "backbone:", len(backbone))

def nw(s1, s2, match=2, mism=-1, gap=-2):
    n, m = len(s1), len(s2)
    prev = [gap * j for j in range(m + 1)]
    ptr = [bytearray(m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        cur = [gap * i] + [0] * m
        ptr[i][0] = 1
        c1 = s1[i-1]
        for j in range(1, m + 1):
            d = prev[j-1] + (match if c1 == s2[j-1] else mism)
            u = prev[j] + gap
            l = cur[j-1] + gap
            best, p = d, 0
            if u > best: best, p = u, 1
            if l > best: best, p = l, 2
            cur[j] = best
            ptr[i][j] = p
        prev = cur
    a1, a2 = [], []
    i, j = n, m
    while i > 0 or j > 0:
        p = ptr[i][j] if (i > 0 and j > 0) else (1 if i > 0 else 2)
        if i > 0 and j > 0 and p == 0:
            a1.append(s1[i-1]); a2.append(s2[j-1]); i -= 1; j -= 1
        elif i > 0 and (j == 0 or p == 1):
            a1.append(s1[i-1]); a2.append('-'); i -= 1
        else:
            a1.append('-'); a2.append(s2[j-1]); j -= 1
    return ''.join(reversed(a1)), ''.join(reversed(a2))

def project(seq, back=None):
    back = back or backbone
    b, q = nw(back, seq)
    out = [qc for bc, qc in zip(b, q) if bc != '-']
    return ''.join(out)

og = read_fa(OG)
og_aln = []
for nm, sq in og:
    if nm.startswith("Squaliobarbus"):
        continue
    pj = project(sq)
    ident = sum(1 for a, b in zip(backbone, pj) if a == b and a != '-') / len(backbone)
    print("  %-42s identity=%.3f gaps=%d" % (nm, ident, pj.count('-')))
    og_aln.append((nm.split('|')[0], pj))

final = [(nm, sq) for nm, sq in recs] + og_aln
L = len(backbone)
with open(os.path.join(OUT, "cytb_all.phy"), 'w') as fh:
    fh.write("%d %d\n" % (len(final), L))
    for nm, sq in final:
        assert len(sq) == L, (nm, len(sq))
        fh.write("%-40s %s\n" % (nm, sq))
print("phylip:", len(final), "x", L)

# 距离统计（仅 118 尾，成对删除）
pop = {}
for l in open(POP):
    f = l.split()
    if len(f) >= 2: pop[f[0]] = f[1]

seqs = dict(recs)
names = sorted(seqs)
def dist(a, b):
    d = 0; n = 0
    for x, y in zip(a, b):
        if x == '-' or y == '-': continue
        n += 1
        if x != y: d += 1
    return d, d / n if n else 0

intra = defaultdict(list); inter = defaultdict(list)
for i, j in itertools.combinations(names, 2):
    d, p = dist(seqs[i], seqs[j])
    bi, bj = pop.get(i), pop.get(j)
    if bi == bj:
        intra[bi].append(p)
    else:
        inter[tuple(sorted([bi, bj]))].append(p)

print("\n=== within-basin Cytb p-distance ===")
for b, v in sorted(intra.items()):
    print("%-8s n_pairs=%4d mean=%.5f  min=%.5f max=%.5f" % (b, len(v), sum(v)/len(v), min(v), max(v)))
print("\n=== between-basin Cytb p-distance ===")
for k, v in sorted(inter.items()):
    print("%-18s n_pairs=%4d mean=%.5f min=%.5f max=%.5f" % ("-".join(k), len(v), sum(v)/len(v), min(v), max(v)))

# 单倍型层级：每个流域的单倍型组成
hap = defaultdict(list)
for nm, sq in recs:
    hap[sq].append(nm)
print("\nhaplotypes:", len(hap))
from collections import Counter
rows = []
for sq, ns in hap.items():
    c = Counter(pop.get(x) for x in ns)
    rows.append((len(ns), sq, sorted(ns), c))
rows.sort(key=lambda x: (-x[0], x[2][0]))
for n, sq, ns, c in rows[:15]:
    print("  n=%2d %s (e.g. %s)" % (n, dict(c), ns[0]))
with open(os.path.join(OUT, "haplotypes_basin.tsv"), 'w') as fh:
    fh.write("haplotype\tn_samples\tsamples\tbasin_composition\n")
    for k, (n, sq, ns, c) in enumerate(rows, 1):
        comp = ";".join("%s:%d" % (b, m) for b, m in sorted(c.items(), key=lambda x: -x[1]))
        fh.write("H%02d\t%d\t%s\t%s\n" % (k, n, ",".join(ns), comp))

# 单倍型 × 流域矩阵（供网络着色）
with open(os.path.join(OUT, "hap_by_basin.tsv"), 'w') as fh:
    basins = sorted({pop.get(x) for x in names})
    fh.write("haplotype\ttotal\t" + "\t".join(basins) + "\n")
    for k, (n, sq, ns, c) in enumerate(rows, 1):
        fh.write("H%02d\t%d\t" % (k, n) + "\t".join(str(c.get(b, 0)) for b in basins) + "\n")
print("written haplotypes_basin.tsv / hap_by_basin.tsv")