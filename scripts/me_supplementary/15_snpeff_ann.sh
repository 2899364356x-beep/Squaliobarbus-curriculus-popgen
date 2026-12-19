#!/bin/bash
set -o pipefail
G=/home/USER/chiyanzunchuli/genomic
W=$G/37_ME_bu
SF=/home/USER/chiyanzunchuli/ruanjian/popgen_env/share/snpeff-5.4.0c-0
export PATH=/home/USER/chiyanzunchuli/ruanjian/popgen_env/bin:$PATH
VCF=$G/12.多样性与分化/inputs/all130.numchr.vcf.gz
OUT=$W/tables/snpeff; mkdir -p $OUT $W/logs

# 1) 候选窗口 BED（is_candidate == True）
awk -F'\t' 'NR>1 && $12=="True" {print $2"\t"$3-1"\t"$4}' \
   $G/16.选择清除与候选基因/tables/16_candidate_windows_origin.txt > $OUT/cand_windows.bed
echo "候选窗口数: $(wc -l < $OUT/cand_windows.bed)"
awk -F'\t' '{s+=$3-$2} END{printf "候选窗口总长: %.2f Mb\n", s/1e6}' $OUT/cand_windows.bed

# 2) 抽取候选窗口 SNP
bcftools view -R $OUT/cand_windows.bed -Oz -o $OUT/cand.vcf.gz $VCF 2>$W/logs/08_bcftools_cand.log
echo "候选窗口 SNP 数: $(bcftools view -H $OUT/cand.vcf.gz | wc -l)"

# 3) 全基因组背景抽样（每 1000 个 SNP 取 1 个）
bcftools view -h $VCF > $OUT/bg.vcf
bcftools view -H $VCF | awk 'NR%1000==1' >> $OUT/bg.vcf
bgzip -f $OUT/bg.vcf && bcftools index -f -t $OUT/bg.vcf.gz
echo "背景 SNP 数: $(bcftools view -H $OUT/bg.vcf.gz | wc -l)"

# 4) snpEff 注释
for tag in cand bg; do
  java -Xmx6g -jar $SF/snpEff.jar ann -noStats curriculus $OUT/$tag.vcf.gz \
      > $OUT/${tag}.ann.vcf 2>$W/logs/08_snpeff_ann_$tag.log
  echo "$tag 注释完成: $(grep -vc '^#' $OUT/${tag}.ann.vcf) 行"
done

# 5) 汇总效应谱
for tag in cand bg; do
  awk -F'\t' '!/^#/ {
      n=split($8,info,";");
      for(i=1;i<=n;i++) if(info[i] ~ /^ANN=/) {ann=info[i]; break}
      sub(/^ANN=/,"",ann);
      m=split(ann,alleles,",");
      for(j=1;j<=m;j++){ k=split(alleles[j],f,"|"); if(k>=3){eff[f[2]]++; imp[f[3]]++} }
    }
    END{
      printf "== %s ==\n", TAG;
      for(e in eff) printf "%s\t%d\n", e, eff[e];
      printf "-- IMPACT --\n";
      for(i in imp) printf "%s\t%d\n", i, imp[i];
    }' TAG=$tag $OUT/${tag}.ann.vcf > $OUT/${tag}_effect_counts.txt
  echo "---- $tag ----"; cat $OUT/${tag}_effect_counts.txt
done
