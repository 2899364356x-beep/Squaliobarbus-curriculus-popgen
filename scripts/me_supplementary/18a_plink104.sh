#!/bin/bash
set -o pipefail
G=/home/USER/chiyanzunchuli/genomic
W=$G/37_ME_bu
export PATH=/home/USER/chiyanzunchuli/ruanjian/popgen_env/bin:$PATH
awk 'BEGIN{OFS="\t"} NR==1{next} {print "0", $1}' $W/tables/05_keep_unrelated.tsv > $W/tables/keep104_2col.txt
wc -l $W/tables/keep104_2col.txt
plink --bfile $G/35_subset118/plink/all118 --keep $W/tables/keep104_2col.txt --allow-extra-chr --allow-no-sex --maf 0.05 --geno 0.2 --thin-count 100000 --recodeA --out $W/tables/sub104 > $W/logs/18_plink104.log 2>&1
echo "plink exit=$?"
tail -4 $W/logs/18_plink104.log
wc -l $W/tables/sub104.raw
