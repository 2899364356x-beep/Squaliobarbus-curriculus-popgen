#!/bin/bash
set -o pipefail
G=/home/USER/chiyanzunchuli/genomic
W=$G/37_ME_bu
export PATH=/home/USER/chiyanzunchuli/ruanjian/popgen_env/bin:$PATH
plink --bfile $G/35_subset118/plink/all118 --allow-extra-chr --allow-no-sex --maf 0.05 --geno 0.2 --thin-count 100000 --recodeA --out $W/tables/sub118 > $W/logs/19_plink118.log 2>&1
echo "plink exit=$?"
grep -E "variants and" $W/logs/19_plink118.log
wc -l $W/tables/sub118.raw
