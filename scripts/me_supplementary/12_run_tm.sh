#!/bin/bash
source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate treemix_env
cd ~/chiyanzunchuli/genomic/37_ME_bu/treemix || exit 1
for m in 1 2 3 4 5; do
  setsid nohup treemix -i tm_counts.gz -o tm_m$m -root HSH-HC -k 500 -m $m \
      > logs_tm_m$m.log 2>&1 < /dev/null &
  sleep 2
done
sleep 5
pgrep -fa "treemix -i" | wc -l
