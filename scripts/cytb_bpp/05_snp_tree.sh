#!/bin/bash
# 05_snp_tree.sh  118 尾核 SNP 最大似然树（IQ-TREE，GTR+F+ASC，UFBoot 1000）
set -uo pipefail
W=$HOME/chiyanzunchuli/genomic/38_cytb_tree
IN=$HOME/chiyanzunchuli/genomic/35_subset118/plink/prune118int
export PATH=$HOME/.conda/envs/bwa_env/bin:$HOME/chiyanzunchuli/ruanjian/popgen_env/bin:$PATH
IQ=$HOME/chiyanzunchuli/ruanjian/iqtree-2.2.2.6-Linux/bin/iqtree2
mkdir -p $W/data/snp $W/out

cd $W/data/snp
if [ ! -s snp118.vcf ]; then
  plink --bfile $IN --allow-extra-chr --keep-allele-order \
        --maf 0.05 --geno 0.10 --hwe 1e-6 midp \
        --recode vcf-iid --out snp118 > $W/logs/05_plink.log 2>&1
  mv snp118.vcf snp118.vcf 2>/dev/null
fi

python3 $W/scripts/vcf2phy.py snp118.vcf $W/data/snp/snp118.phy 100000 2>&1 | tee $W/logs/05_vcf2phy.log

cd $W/out
$IQ -s $W/data/snp/snp118.phy -st DNA -m GTR+F+ASC -B 1000 -T 4 \
    --prefix snp118_ml -redo > $W/logs/05_iqtree.log 2>&1
echo SNPTREE_DONE