#!/bin/bash
# 02_run_mpileup.sh  118 尾在 Cytb 区间（AP011218.1:14,406-15,545）的变异检测
set -euo pipefail
ROOT=$HOME/chiyanzunchuli/genomic/38_cytb_tree
REF=$HOME/chiyanzunchuli/mitochondrial/mitochondrial-DNA-AP011218.1/mitochondrial-DNA-AP011218.1.fasta
export PATH=$HOME/chiyanzunchuli/ruanjian/popgen_env/bin:$PATH

# 参考序列转单行，供后续按坐标截取
python3 - "$REF" "$ROOT/data/mt1line.fa" <<'PY'
import sys
src, dst = sys.argv[1], sys.argv[2]
h = None; seq = []
for line in open(src):
    if line.startswith('>'):
        h = line.strip()
    else:
        seq.append(line.strip())
s = ''.join(seq)
open(dst, 'w').write('%s\n%s\n' % (h, s))
print('ref length', len(s))
PY

bcftools mpileup -f $REF -r AP011218.1:14406-15545 \
  -b $ROOT/data/bamlist.txt -d 6000 -q 20 -Q 20 -a AD,DP -Ou 2> $ROOT/out/mpileup.log \
| bcftools call -mv -Ou 2>> $ROOT/out/mpileup.log \
| bcftools view -v snps -Oz -o $ROOT/out/cytb118.raw.vcf.gz 2>> $ROOT/out/mpileup.log

tabix -f -p vcf $ROOT/out/cytb118.raw.vcf.gz
echo "sites: $(zcat $ROOT/out/cytb118.raw.vcf.gz | grep -vc '^#')"
echo "samples: $(zcat $ROOT/out/cytb118.raw.vcf.gz | grep -m1 '^#CHROM' | awk -F'\t' '{print NF-9}')"