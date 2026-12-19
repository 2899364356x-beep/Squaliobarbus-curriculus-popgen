#!/bin/bash
# 02b_extract_mt.sh  从未比对读段回收线粒体 reads，逐尾比对到 AP011218.1
set -uo pipefail
W=$HOME/chiyanzunchuli/genomic/38_cytb_tree
REF=$HOME/chiyanzunchuli/mitochondrial/mitochondrial-DNA-AP011218.1/mitochondrial-DNA-AP011218.1.fasta
export PATH=$HOME/.conda/envs/bwa_env/bin:$HOME/chiyanzunchuli/ruanjian/popgen_env/bin:$PATH

mkdir -p $W/data/mt_bam $W/data/mt_fq $W/logs
if [ ! -f ${REF}.bwt ]; then bwa index $REF; fi

: > $W/logs/02b_progress.log
while IFS=$'\t' read -r s bam; do
  out=$W/data/mt_bam/$s.mt.bam
  if [ -s $out ]; then echo "SKIP $s" >> $W/logs/02b_progress.log; continue; fi
  fq=$W/data/mt_fq/$s.fq
  samtools view -b -f 4 -F 0x900 -@ 2 "$bam" 2>/dev/null | samtools bam2fq - > $fq 2>/dev/null
  n=$(($(wc -l < $fq)/4))
  if [ "$n" -lt 200 ]; then echo "LOWREADS $s $n" >> $W/logs/02b_progress.log; rm -f $fq; continue; fi
  bwa mem -t 2 -v 1 $REF $fq 2>/dev/null | samtools sort -@ 2 -o $out - 2>/dev/null
  samtools index $out
  m=$(samtools view -c -F 4 $out)
  echo "OK $s reads=$n mapped_mt=$m" >> $W/logs/02b_progress.log
  rm -f $fq
done < $W/data/sample_bam.tsv

echo ALLDONE >> $W/logs/02b_progress.log