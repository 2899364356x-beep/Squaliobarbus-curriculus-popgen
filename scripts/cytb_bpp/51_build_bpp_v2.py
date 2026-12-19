#!/usr/bin/env python3
# 51_build_bpp_v2.py  用 phase2 全基因组相位 VCF 构建 BPP 输入（1 kb 窗口，≥3 SNP）
import os, sys, gzip, subprocess, random
from collections import Counter, defaultdict

W = os.path.expanduser("~/chiyanzunchuli/genomic/38_cytb_tree")
OUT = os.path.join(W, "bpp"); os.makedirs(OUT, exist_ok=True)
VCF = os.path.expanduser("~/chiyanzunchuli/genomic/35_subset118/phase2/phased.vcf.gz")
FAM = os.path.expanduser("~/chiyanzunchuli/genomic/35_subset118/plink/prune118int.fam")
FA = os.path.expanduser("~/chiyanzunchuli/genomic/GCA_046118805.1_ASM4611880v1_genomic/GCA_046118805.1_ASM4611880v1_genomic.fna")
POP = os.path.expanduser("~/chiyanzunchuli/genomic/12.多样性与分化/inputs/pop_basin.txt")

WIN, MINSNP, SPACING, TARGET = 1000, 3, 100000, 120
samples = [l.split()[1] for l in open(FAM)]
ns = len(samples)
cmap = {str(i): "CM1002%02d.1" % (59 + i) for i in range(1, 25)}

data = defaultdict(list)
for line in gzip.open(VCF, 'rt'):
    if line.startswith('#'): continue
    f = line.rstrip('\n').split('\t')
    if len(f) != 9 + ns: continue
    c = f[0]
    if c not in cmap: continue
    ref, alt = f[3].upper(), f[4].upper()
    if len(ref) != 1 or len(alt) != 1 or ref not in 'ACGT' or alt not in 'ACGT': continue
    gts = [g.split(':')[0].replace('|', '/') for g in f[9:]]
    if any('.' in x for x in gts): continue
    data[c].append((int(f[1]), ref, alt, gts))
print("records:", sum(len(v) for v in data.values()), "chroms:", len(data))

picked = []
for c in sorted(data, key=lambda x: int(x)):
    v = sorted(data[c]); i = 0; last = -10**9
    while i < len(v):
        s = v[i][0]; j = i
        while j < len(v) and v[j][0] < s + WIN: j += 1
        if j - i >= MINSNP and s - last >= SPACING:
            picked.append((c, s, s + WIN - 1, v[i:j])); last = s
        i = j
print("candidates:", len(picked))
random.seed(20261215)
if len(picked) > TARGET:
    step = len(picked) / TARGET
    sel = [picked[int(k * step)] for k in range(TARGET)]
else:
    sel = picked
print("selected:", len(sel), "per chrom:", dict(Counter(c for c, *_ in sel)))

def get_ref(chrom, start, end):
    cm = cmap[chrom]
    out = subprocess.run(["samtools", "faidx", FA, "%s:%d-%d" % (cm, start, end)],
                         capture_output=True, text=True)
    seq = "".join(l.strip() for l in out.stdout.splitlines() if not l.startswith('>'))
    return seq.upper()

seqfile = os.path.join(OUT, "bpp_loci.phy")
meta = open(os.path.join(OUT, "loci_meta.tsv"), "w")
meta.write("locus\tchrom_cm\tstart\tend\tn_snp\n")
nw = 0
with open(seqfile, "w") as fh:
    for c, start, end, recs in sel:
        rs = get_ref(c, start, end)
        if len(rs) != end - start + 1:
            continue
        seqs = []
        for k in range(ns):
            s = list(rs)
            for (pos, ref, alt, gts) in recs:
                a = gts[k].split('/')
                allele = a[0] if random.random() < 0.5 else a[1]
                s[pos - start] = alt if allele == '1' else ref
            seqs.append("".join(s))
        nw += 1
        fh.write("%d %d\n" % (ns, len(rs)))
        for nm, sq in zip(samples, seqs):
            fh.write("%-24s%s\n" % (nm, sq))
        meta.write("L%03d\t%s\t%d\t%d\t%d\n" % (nw, cmap[c], start, end, len(recs)))
meta.close()

pop = {}
for l in open(POP):
    f = l.split()
    if len(f) >= 2: pop[f[0]] = f[1]
with open(os.path.join(OUT, "imap.txt"), "w") as fh:
    for nm in samples:
        fh.write("%s\t%s\n" % (nm, pop[nm]))
print("loci written:", nw, dict(Counter(pop[n] for n in samples)))
open(os.path.join(OUT, "nloci.txt"), "w").write(str(nw))