#!/bin/bash
# 07_cytb_snp_only.sh  只检 SNP（跳过 indel），保证坐标锚定，逐尾生成 1,140 bp Cytb
set -uo pipefail
W=$HOME/chiyanzunchuli/genomic/38_cytb_tree
REF=$HOME/chiyanzunchuli/genomic/GCA_046118805.1_ASM4611880v1_genomic/GCA_046118805.1_ASM4611880v1_genomic.fna
REG="JBJUSD010000041.1:9220-10359"
export PATH=$HOME/.conda/envs/bwa_env/bin:$HOME/chiyanzunchuli/ruanjian/popgen_env/bin:$PATH
mkdir -p $W/data/cytb_snpvcf
samtools faidx $REF "$REG" | sed '1s/^>.*/>Cytb_1140/' > $W/data/cytb_ref1140.fa

: > $W/logs/07_progress.log
while IFS=$'\t' read -r s bam; do
  vcf=$W/data/cytb_snpvcf/$s.vcf.gz
  [ -s $vcf ] && { echo "SKIP $s" >> $W/logs/07_progress.log; continue; }
  bcftools mpileup -f $REF -r $REG -I -q 20 -Q 20 -d 2000 -a FORMAT/DP -Ou "$bam" 2>>$W/logs/07_err.log \
    | bcftools call -mv -Oz -o $vcf 2>>$W/logs/07_err.log
  bcftools index -f $vcf 2>>$W/logs/07_err.log
  nv=$(bcftools view -H $vcf 2>/dev/null | wc -l)
  echo "OK $s snps_in_window=$nv" >> $W/logs/07_progress.log
done < $W/data/sample_bam.tsv
echo ALLDONE >> $W/logs/07_progress.log