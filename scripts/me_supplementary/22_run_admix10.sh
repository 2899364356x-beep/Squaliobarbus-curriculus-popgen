#!/bin/bash
# 22_run_admix10.sh  同一面板(admix.thin,130尾) 上 10 个随机种子重复 K=2..8，供 pong 判定聚类模式
ROOT=$HOME/chiyanzunchuli/genomic
SRC=$ROOT/0.9-2Adminxture
OUT=$ROOT/37_ME_bu/admix10s
ADMIX=$HOME/.conda/envs/admixture_env/bin/admixture
mkdir -p $OUT
cd $OUT
# 复制面板
cp $SRC/admix.thin.bed $SRC/admix.thin.bim $SRC/admix.thin.fam $OUT/ 2>/dev/null
echo "SNP=$(wc -l < admix.thin.bim)  IND=$(wc -l < admix.thin.fam)"

runone() {
  K=$1; S=$2
  D=K${K}_s${S}
  mkdir -p $D
  seed=$(( K*1000 + S*7 + 42 ))
  $ADMIX -j1 --cv -s $seed admix.thin.bed $K > $D/run.log 2>&1
  mv admix.thin.${K}.Q $D/admix.thin.${K}.Q 2>/dev/null
  mv admix.thin.${K}.P $D/admix.thin.${K}.P 2>/dev/null
}
export -f runone
export ADMIX

for K in 2 3 4 5 6 7 8; do
  for S in 1 2 3 4 5 6 7 8 9 10; do echo "$K $S"; done
done > jobs.txt

xargs -a jobs.txt -n 2 -P 4 bash -c 'runone $0 $1' > xargs.log 2>&1

> cv_all.tsv
for d in K*_s*/run.log; do
  k=$(basename $(dirname $d) | sed 's/K([0-9]*)_s.*/\1/')
  v=$(grep -oE 'CV error \(K=[0-9]+\): [0-9.]+' $d | awk '{print $NF}')
  printf "%s\t%s\t%s\n" "$(basename $(dirname $d))" "$k" "$v" >> cv_all.tsv
done
echo "N_Q=$(ls K*_s*/admix.thin.*.Q | wc -l)"
echo ADMIX10_DONE
