#!/usr/bin/env python3
# 03_find_mito_in_assembly.py  在参考基因组组装中定位线粒体来源序列（Cytb 起始基序）
import sys, re

fna = "/home/USER/chiyanzunchuli/genomic/GCA_046118805.1_ASM4611880v1_genomic/GCA_046118805.1_ASM4611880v1_genomic.fna"
motif = "ATGGCAAGCCTACGAAAAACCCAC"

name = None
buf = []
hits = []
for line in open(fna):
    if line.startswith('>'):
        if name and buf:
            s = ''.join(buf)
            i = s.find(motif)
            if i >= 0:
                hits.append((name, len(s), i))
        name = line[1:].strip()
        buf = []
    else:
        buf.append(line.strip())
if name and buf:
    s = ''.join(buf)
    i = s.find(motif)
    if i >= 0:
        hits.append((name, len(s), i))

for h in hits:
    print("HIT\t%s\tlen=%d\tcytb_start0=%d" % h)
print("done, hits=%d" % len(hits))