#!/usr/bin/env python3
# 50_locus_stats.py  统计不同窗口大小下的可用位点数，用于确定 BPP 位点策略
import os, gzip
from collections import defaultdict
VCF = os.path.expanduser("~/chiyanzunchuli/genomic/35_subset118/phase2/phased.vcf.gz")
FAM = os.path.expanduser("~/chiyanzunchuli/genomic/35_subset118/plink/prune118int.fam")
ns = sum(1 for _ in open(FAM))
pos = defaultdict(list)
nmiss = 0
n = 0
for line in gzip.open(VCF, 'rt'):
    if line.startswith('#'): continue
    f = line.rstrip('\n').split('\t')
    if len(f) != 9 + ns: continue
    gt = [g.split(':')[0] for g in f[9:]]
    if any('.' in x for x in gt):
        nmiss += 1
        continue
    pos[f[0]].append(int(f[1]))
    n += 1
print("samples:", ns, "complete-call SNPs:", n, "with missing:", nmiss)
print("chroms:", len(pos), "total SNP:", sum(len(v) for v in pos.values()))
genome = 0
for c, v in pos.items():
    v.sort()
    genome += v[-1]

for win, minsnp, spacing in [(1000,3,100000),(2000,4,200000),(2000,6,200000),(5000,8,250000),(5000,10,250000),(3000,6,150000)]:
    cands = 0
    for c, v in pos.items():
        i = 0; last = -10**9
        while i < len(v):
            s = v[i]
            j = i
            while j < len(v) and v[j] < s + win: j += 1
            if j - i >= minsnp and s - last >= spacing:
                cands += 1; last = s
            i = j
    print("win=%d bp, >=%d SNP, spacing=%d kb -> %d 个候选位点" % (win, minsnp, spacing // 1000, cands))
print("approx genome span (sum of max pos): %.2f Gb" % (genome / 1e9))