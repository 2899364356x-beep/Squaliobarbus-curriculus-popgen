#!/bin/bash
# 04c_cytb_consensus.sh  对整条 Chr41 做一致性序列，再切出 Cytb 1,140 bp
set -uo pipefail
W=$HOME/chiyanzunchuli/genomic/38_cytb_tree
REF=$HOME/chiyanzunchuli/genomic/GCA_046118805.1_ASM4611880v1_genomic/GCA_046118805.1_ASM4611880v1_genomic.fna
FULL="JBJUSD010000041.1:1-16617"
CYT="JBJUSD010000041.1:9220-10359"
export PATH=$HOME/.conda/envs/bwa_env/bin:$HOME/chiyanzunchuli/ruanjian/popgen_env/bin:$PATH
mkdir -p $W/data/cytb_fa3 $W/data/cytb_vcf3 $W/data/mtfull
samtools faidx $REF "$FULL" | sed '1s/^>.*/>JBJUSD010000041.1/' > $W/data/mtfull/chr41.fa

: > $W/logs/04c_progress.log
while IFS=$'\t' read -r s bam; do
  fa=$W/data/cytb_fa3/$s.fa
  if [ -s $fa ]; then echo "SKIP $s" >> $W/logs/04c_progress.log; continue; fi
  vcf=$W/data/cytb_vcf3/$s.vcf.gz
  bcftools mpileup -f $REF -r $FULL -q 20 -Q 20 -d 1000 -a AD -Ou "$bam" 2>>$W/logs/04c_err.log \
    | bcftools call -mv -Oz -o $vcf 2>>$W/logs/04c_err.log
  bcftools index -f $vcf 2>>$W/logs/04c_err.log
  bcftools consensus -f $W/data/mtfull/chr41.fa $vcf 2>>$W/logs/04c_err.log > $W/data/mtfull/$s.cons.fa
  samtools faidx -n 80 $W/data/mtfull/$s.cons.fa JBJUSD010000041.1:9220-10359 2>/dev/null \
    | sed "1s/^>.*/>$s/" > $fa
  nb=$(grep -v '>' $fa | tr -d '\n' | tr -d 'Nn' | wc -c)
  nv=$(bcftools view -H $vcf 2>/dev/null | wc -l)
  echo "OK $s len=$nb variants=$nv" >> $W/logs/04c_progress.log
  rm -f $W/data/mtfull/$s.cons.fa
done < $W/data/sample_bam.tsv
echo ALLDONE >> $W/logs/04c_progress.log