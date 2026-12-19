#!/bin/bash
set -o pipefail
G=/home/USER/chiyanzunchuli/genomic
D12="$G/12.多样性与分化"
W="$G/37_ME_bu"
export PATH=/home/USER/chiyanzunchuli/ruanjian/popgen_env/bin:$PATH

# 1) 生成 104 尾无关个体的 basin 群体文件
awk 'NR==FNR{keep[$1]=1; next} ($1 in keep){print $1, $2}' \
   "$W/tables/05_keep_unrelated.tsv" "$D12/inputs/pop_basin.txt" > "$W/tables/pop_basin_104.txt"
echo "pop_basin_104 行数: $(wc -l < $W/tables/pop_basin_104.txt)"
awk '{print $2}' "$W/tables/pop_basin_104.txt" | sort | uniq -c

# 2) pixy 重算 104 尾 50kb pi + fst（后台）
mkdir -p "$W/tables/pixy104" "$W/logs"
setsid nohup /home/USER/chiyanzunchuli/ruanjian/popgen_env/bin/pixy \
  --stats pi fst \
  --vcf "$D12/inputs/all130.numchr.vcf.gz" \
  --populations "$W/tables/pop_basin_104.txt" \
  --bed_file "$D12/inputs/windows_50kb.numchr.bed" \
  --bypass_invariant_check --n_cores 2 \
  --output_folder "$W/tables/pixy104" --output_prefix basin104_50kb \
  > "$W/logs/pixy104.log" 2>&1 < /dev/null &
echo "pixy 已启动 PID $!"
echo "=== 现有 50kb fst 表头 ==="
head -2 "$D12/outputs/basin_50kb_fst.txt"
echo "=== 现有 50kb pi 表头 ==="
head -2 "$D12/outputs/basin_50kb_pi.txt"
echo "=== 区域级置换结果 ==="
head -5 "$G/24_审稿证据/25_区域级游程置换.txt"
