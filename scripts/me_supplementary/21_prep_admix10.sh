#!/bin/bash
# 21_prep_admix10.sh  LD 剪枝到 ADMIXTURE 常规密度，并计时一次运行
set -e
ROOT=$HOME/chiyanzunchuli/genomic
P=$ROOT/35_subset118/plink/prune118int
OUT=$ROOT/37_ME_bu/admix10
PLINK=$HOME/chiyanzunchuli/ruanjian/popgen_env/bin/plink
ADMIX=$HOME/.conda/envs/admixture_env/bin/admixture
mkdir -p $OUT
cd $OUT
$PLINK --bfile $P --maf 0.05 --geno 0.2 --indep-pairwise 50 5 0.2 \
       --allow-extra-chr --allow-no-sex --out thin118 > thin.log 2>&1
$PLINK --bfile $P --extract thin118.prune.in --make-bed \
       --allow-extra-chr --allow-no-sex --out admix118 > make.log 2>&1
echo "SNP_after_thin=$(wc -l < admix118.bim)"
echo "SAMPLE=$(wc -l < admix118.fam)"
# 计时一次 K=3 seed=42
/usr/bin/time -v $ADMIX -j1 --cv -s 42 admix118.bed 3 > time_K3.log 2> time_K3.time
grep -E "CV error|Elapsed" time_K3.log time_K3.time || true
mv admix118.3.Q K3_timing.Q
echo PREP_DONE
