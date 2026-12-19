#!/bin/bash
# 01_prep.sh  建立 118 尾样本与 BAM 的映射（只读原始数据，不做任何改写）
set -euo pipefail
ROOT=$HOME/chiyanzunchuli/genomic
W=$ROOT/38_cytb_tree
mkdir -p $W/{data,out,scripts}

FAM=$ROOT/35_subset118/plink/prune118int.fam
B1=$ROOT/01~03beifen/1/03.Picard
B2=$ROOT/01~03beifen/2/03.Picard

: > $W/data/sample_bam.tsv
miss=0
while read -r s; do
  f=""
  # 命名在两批之间不一致：批1为 sort.markdup.bam，批2为 dedup.bam
  for cand in "$s" "${s//_/-}" "${s//-/_}"; do
    for d in "$B1" "$B2"; do
      if [ -z "$f" ] && [ -f "$d/$cand.dedup.bam" ];  then f="$d/$cand.dedup.bam"; fi
      if [ -z "$f" ] && [ -f "$d/$cand.sort.markdup.bam" ]; then f="$d/$cand.sort.markdup.bam"; fi
    done
  done
  if [ -n "$f" ]; then
    printf "%s\t%s\n" "$s" "$f" >> $W/data/sample_bam.tsv
  else
    echo "MISSING $s" >&2; miss=$((miss+1))
  fi
done < <(cut -f2 $FAM)

echo "mapped: $(wc -l < $W/data/sample_bam.tsv)  missing: $miss"
cut -f2 $W/data/sample_bam.tsv > $W/data/bamlist.txt