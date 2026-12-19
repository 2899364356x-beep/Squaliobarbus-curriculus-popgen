#!/bin/bash
# 30_snp_sensitivity.sh  剔除 HH-YC001 后重跑 SNP 树（敏感性检验）
set -uo pipefail
W=$HOME/chiyanzunchuli/genomic/38_cytb_tree
IQ=$HOME/chiyanzunchuli/ruanjian/iqtree-2.2.2.6-Linux/bin/iqtree2
cd $W/data/snp
grep -v "^HH-YC001 " snp118.phy > snp117.phy
python3 - <<'PY'
import os
p=os.path.expanduser("~/chiyanzunchuli/genomic/38_cytb_tree/data/snp/snp117.phy")
lines=open(p).read().splitlines()
h=lines[0].split()
h[0]=str(int(h[0])-1)
lines[0]=" ".join(h)
open(p,"w").write("\n".join(lines)+"\n")
print("removed one tip, new header:", lines[0])
PY
cd $W/out
$IQ -s $W/data/snp/snp117.phy -st DNA -m GTR+F+ASC -B 1000 -T 2 --prefix snp117_asc -redo > $W/logs/30_iqtree.log 2>&1
if grep -q "Invalid use of +ASC" $W/logs/30_iqtree.log; then
  echo "retry on varsites alignment"
  $IQ -s snp117_asc.varsites.phy -st DNA -m GTR+F+ASC -B 1000 -T 2 --prefix snp117_asc2 -redo > $W/logs/30b_iqtree.log 2>&1
  echo TREE=snp117_asc2
else
  echo TREE=snp117_asc
fi
echo SENS_DONE