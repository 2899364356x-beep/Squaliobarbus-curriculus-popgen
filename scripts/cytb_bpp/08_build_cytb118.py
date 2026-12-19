#!/usr/bin/env python3
# 08_build_cytb118.py  依据 SNP-only VCF 在固定坐标上重建 118 尾 Cytb 序列
import os, glob, gzip, sys
from collections import Counter

W = os.path.expanduser("~/chiyanzunchuli/genomic/38_cytb_tree")
REF = os.path.join(W, "data/cytb_ref1140.fa")
VC = os.path.join(W, "data/cytb_snpvcf")
OUT = os.path.join(W, "data/cytb_tree")
os.makedirs(OUT, exist_ok=True)

def read_fa(p):
    name, buf = None, []
    for line in open(p):
        line = line.strip()
        if line.startswith('>'):
            if name: return name, ''.join(buf).upper()
            name, buf = line[1:], []
        elif line:
            buf.append(line)
    return name, ''.join(buf).upper()

_, ref = read_fa(REF)
print("ref window length:", len(ref))
START = 9220  # 区段起始 1-based 坐标

MINDP = 20
seqs = {}
stats = []
for vcf in sorted(glob.glob(os.path.join(VC, "*.vcf.gz"))):
    s = os.path.basename(vcf).replace(".vcf.gz", "")
    sq = list(ref)
    napp = 0
    for line in gzip.open(vcf, 'rt'):
        if line.startswith('#'): continue
        f = line.rstrip('\n').split('\t')
        pos = int(f[1])
        if len(f[3]) != 1 or len(f[4]) != 1: continue
        idx = pos - START
        if idx < 0 or idx >= len(sq): continue
        fmt = f[8].split(':')
        smp = f[9].split(':')
        gt = smp[0]
        dp = None
        if 'DP' in fmt:
            try: dp = int(smp[fmt.index('DP')])
            except: dp = None
        if dp is not None and dp < MINDP: continue
        al = [a for a in gt.replace('|', '/').split('/') if a not in ('.', '')]
        if not al: continue
        if '1' in al:          # 含 ALT：mtDNA 视为同质，取 ALT
            sq[idx] = f[4].upper()
            napp += 1
    seqs[s] = ''.join(sq)
    stats.append((s, napp))

print("rebuilt:", len(seqs))
print("mean SNPs applied: %.1f" % (sum(n for _, n in stats) / max(1, len(stats))))

tab = {
 'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
 'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
 'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
 'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
 'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
 'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
 'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
 'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}

def tr(s):
    return ''.join(tab.get(s[i:i+3], 'X') for i in range(0, len(s) - 2, 3))

prot_ref = tr(ref)
print("ref protein (first 40):", prot_ref[:40], "length:", len(prot_ref))
print("ref internal stops:", prot_ref[:-1].count('*'))

bad = [(s, tr(q)[:-1].count('*')) for s, q in seqs.items() if tr(q)[:-1].count('*') > 0]
print("samples with internal stop:", len(bad), bad[:5])

# 单倍型
hap = {}
for s, q in seqs.items():
    hap.setdefault(q, []).append(s)
print("haplotypes:", len(hap), "sizes:", sorted((len(v) for v in hap.values()), reverse=True)[:12])

var = sum(1 for i in range(len(ref)) if len(set(q[i] for q in seqs.values())) > 1)
print("variable sites within 118:", var)

with open(os.path.join(OUT, "cytb118.fa"), 'w') as fh:
    for s in sorted(seqs):
        fh.write(">%s\n" % s)
        q = seqs[s]
        for i in range(0, len(q), 70):
            fh.write(q[i:i+70] + "\n")

# 单倍型表
with open(os.path.join(OUT, "haplotype_table.tsv"), 'w') as fh:
    fh.write("sample\thaplotype\tsnps_vs_ref\n")
    hid = {q: "H%02d" % (i + 1) for i, q in enumerate(sorted(hap, key=lambda x: -len(hap[x])))}
    nd = dict(stats)
    for s in sorted(seqs):
        fh.write("%s\t%s\t%d\n" % (s, hid[seqs[s]], nd.get(s, 0)))
print("written cytb118.fa + haplotype_table.tsv")