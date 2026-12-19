#!/bin/bash
set -o pipefail
G=/home/USER/chiyanzunchuli/genomic
W=$G/37_ME_bu
SF=/home/USER/chiyanzunchuli/ruanjian/popgen_env/share/snpeff-5.4.0c-0
export PATH=/home/USER/chiyanzunchuli/ruanjian/popgen_env/bin:$PATH
VCF=$G/12.多样性与分化/inputs/all130.numchr.vcf.gz
OUT=$W/tables/snpeff; mkdir -p $OUT $W/logs

# --- A. pixy 104 群体文件改 TAB ---
awk 'NR==FNR{keep[$1]=1; next} ($1 in keep){print $1"\t"$2}' \
   "$W/tables/05_keep_unrelated.tsv" "$G/12.多样性与分化/inputs/pop_basin.txt" \
   > "$W/tables/pop_basin_104.txt"
head -2 "$W/tables/pop_basin_104.txt" | cat -A

setsid nohup /home/USER/chiyanzunchuli/ruanjian/popgen_env/bin/pixy \
  --stats pi fst --vcf "$VCF" --populations "$W/tables/pop_basin_104.txt" \
  --bed_file "$G/12.多样性与分化/inputs/windows_50kb.numchr.bed" \
  --bypass_invariant_check --n_cores 2 \
  --output_folder "$W/tables/pixy104" --output_prefix basin104_50kb \
  > "$W/logs/pixy104.log" 2>&1 < /dev/null &
echo "pixy pid=$!"

# --- B. 候选窗口 BED（第13列）---
awk -F'\t' 'NR>1 && $13=="True" {print $2"\t"$3-1"\t"$4}' \
   "$G/16.选择清除与候选基因/tables/16_candidate_windows_origin.txt" > $OUT/cand_windows.bed
echo "候选窗口数: $(wc -l < $OUT/cand_windows.bed)"
awk -F'\t' '{s+=$3-$2} END{printf "总长 %.2f Mb\n", s/1e6}' $OUT/cand_windows.bed

# --- C. 候选窗口 SNP ---
bcftools view -R $OUT/cand_windows.bed -Oz -o $OUT/cand.vcf.gz $VCF
bcftools index -f -t $OUT/cand.vcf.gz
echo "候选SNP: $(bcftools view -H $OUT/cand.vcf.gz | wc -l)"

# --- D. 背景抽样（若未完成）---
if [ ! -s $OUT/bg.vcf.gz ]; then
  bcftools view -h $VCF > $OUT/bg.vcf
  bcftools view -H $VCF | awk 'NR%1000==1' >> $OUT/bg.vcf
  bgzip -f $OUT/bg.vcf; bcftools index -f -t $OUT/bg.vcf.gz
fi
echo "背景SNP: $(bcftools view -H $OUT/bg.vcf.gz | wc -l)"

# --- E. snpEff 注释 ---
for tag in cand bg; do
  java -Xmx6g -jar $SF/snpEff.jar ann -noStats curriculus $OUT/$tag.vcf.gz \
      > $OUT/${tag}.ann.vcf 2> $W/logs/08_snpeff_ann_$tag.log
  echo "$tag done"
done

# --- F. 效应谱 ---
for tag in cand bg; do
  awk -F'\t' '!/^#/{
      n=split($8,info,";"); ann="";
      for(i=1;i<=n;i++) if(info[i] ~ /^ANN=/){ann=info[i]; break}
      sub(/^ANN=/,"",ann); m=split(ann,a,",");
      for(j=1;j<=m;j++){k=split(a[j],f,"|"); if(k>=3){eff[f[2]]++; imp[f[3]]++}}
    }
    END{
      printf "== effects ==\n";
      for(e in eff) printf "%s\t%d\n", e, eff[e];
      printf "== impact ==\n";
      for(i in imp) printf "%s\t%d\n", i, imp[i];
    }' $OUT/${tag}.ann.vcf > $OUT/${tag}_effect_counts.txt
done
echo "ALL DONE $(date)"
