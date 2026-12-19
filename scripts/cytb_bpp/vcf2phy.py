#!/usr/bin/env python3
# vcf2phy.py  VCF -> PHYLIP（按染色体均匀抽样 SNP，IUPAC 编码杂合位点）
import sys, random, gzip
from collections import defaultdict

vcf, out, nsnp = sys.argv[1], sys.argv[2], int(sys.argv[3])
random.seed(20261214)

op = gzip.open if vcf.endswith('.gz') else open
samples = []
records = []
for line in op(vcf, 'rt'):
    if line.startswith('##'):
        continue
    if line.startswith('#CHROM'):
        samples = line.rstrip('\n').split('\t')[9:]
        continue
    f = line.rstrip('\n').split('\t')
    ref, alt = f[3].upper(), f[4].upper()
    if len(ref) != 1 or len(alt) != 1 or ref not in 'ACGT' or alt not in 'ACGT':
        continue
    records.append(f)

print("total biallelic SNP:", len(records))
if len(records) > nsnp:
    idx = sorted(random.sample(range(len(records)), nsnp))
    records = [records[i] for i in idx]
print("used SNP:", len(records))

iupac = {('A','A'):'A',('C','C'):'C',('G','G'):'G',('T','T'):'T',
         ('A','G'):'R',('G','A'):'R',('C','T'):'Y',('T','C'):'Y',
         ('A','C'):'M',('C','A'):'M',('G','T'):'K',('T','G'):'K',
         ('A','T'):'W',('T','A'):'W',('C','G'):'S',('G','C'):'S'}

seqs = ['' for _ in samples]
for f in records:
    ref, alt = f[3].upper(), f[4].upper()
    gts = f[9:]
    alleles = []
    ok = True
    for g in gts:
        gt = g.split(':')[0]
        if gt in ('./.', '.|.', '.', './.:.'):
            ok = False; break
        a = gt.replace('|', '/').split('/')
        s = set()
        for x in a:
            if x == '0': s.add(ref)
            elif x == '1': s.add(alt)
        if len(s) == 1:
            alleles.append(list(s)[0])
        elif len(s) == 2:
            alleles.append(iupac.get(tuple(sorted(s)), 'N'))
        else:
            alleles.append('N')
    if not ok:
        continue
    for i, a in enumerate(alleles):
        seqs[i] += a

with open(out, 'w') as fh:
    fh.write("%d %d\n" % (len(samples), len(seqs[0])))
    for s, q in zip(samples, seqs):
        nm = s.replace(' ', '_')
        fh.write("%-30s %s\n" % (nm, q))
print("written:", out, len(samples), "x", len(seqs[0]))