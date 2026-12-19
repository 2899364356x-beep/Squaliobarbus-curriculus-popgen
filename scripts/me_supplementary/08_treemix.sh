#!/bin/bash
set -o pipefail
W=/home/USER/chiyanzunchuli/genomic/37_ME_bu
D=/home/USER/chiyanzunchuli/genomic
R=/home/USER/chiyanzunchuli/ruanjian/r_extra_env/bin/Rscript
mkdir -p "$W/treemix" "$W/logs"
cd "$W/treemix" || exit 1

source /home/USER/miniforge3/etc/profile.d/conda.sh
conda activate treemix_env || { echo "conda activate 失败"; exit 1; }
command -v treemix || { echo "treemix 缺失"; exit 1; }

if [ ! -f treemix.frq.gz ]; then
  gzip -c freq.frq.strat > freq.frq.strat.gz
  $R "$W/scripts/10_make_treemix_input.R" freq.frq.strat.gz treemix.frq.gz > conv.log 2>&1
  tail -2 conv.log
fi
echo "输入行数: $(zcat treemix.frq.gz | wc -l)"

ROOT=$(awk '$4=="Pearl"{print $1}' "$D/13.环境变量与采样地图/tables/13_env_reduced_origin.txt" | head -1)
echo "定根样点 = $ROOT"

for m in 0 1 2 3 4 5; do
  echo "[$(date '+%F %T')] treemix -m $m"
  treemix -i treemix.frq.gz -o "tm_m$m" -root "$ROOT" -k 500 -m $m -se > "tm_m$m.log" 2>&1
  echo "  exit=$?"
done

for m in 0 1 2; do
  mkdir -p "bs$m"
  for i in $(seq 1 50); do
    treemix -i treemix.frq.gz -o "bs$m/rep$i" -root "$ROOT" -k 500 -m $m -bootstrap -block 100 -se > "bs$m/rep$i.log" 2>&1
  done
  echo "[$(date '+%F %T')] bootstrap m=$m done"
done
echo "[$(date '+%F %T')] TREEMIX_ALL_DONE"
