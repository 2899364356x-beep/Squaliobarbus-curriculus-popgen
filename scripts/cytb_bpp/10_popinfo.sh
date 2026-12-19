#!/bin/bash
# 10_popinfo.sh  取群体标签并与 118 尾对齐
W=$HOME/chiyanzunchuli/genomic/38_cytb_tree
P=$HOME/chiyanzunchuli/genomic/12.多样性与分化/inputs/pop_basin.txt
S=$HOME/chiyanzunchuli/genomic/12.多样性与分化/inputs/pop_site.txt
echo "=== pop_basin head ==="; head -5 $P; echo "lines=$(wc -l < $P)"
echo "=== pop_site head ==="; head -5 $S; echo "lines=$(wc -l < $S)"
echo "=== 交集检查 ==="
awk 'NR==FNR{a[$1]=1; next} {print $1}' $P $W/data/cytb_tree/haplotype_table.tsv > /dev/null 2>&1
python3 - <<'PY'
import os
W=os.path.expanduser("~/chiyanzunchuli/genomic/38_cytb_tree")
p=os.path.expanduser("~/chiyanzunchuli/genomic/12.多样性与分化/inputs/pop_basin.txt")
samples=[l.split('\t')[0] for l in open(os.path.join(W,"data/cytb_tree/haplotype_table.tsv")).read().splitlines()[1:] if l.strip()]
mp={}
mps={}
for l in open(p):
    f=l.split()
    if len(f)>=2: mp[f[0]]=f[1]
print("pop_basin entries:", len(mp))
miss=[x for x in samples if x not in mp]
print("missing:", len(miss), miss[:5])
from collections import Counter
print("basin distribution:", Counter(mp.get(x,'NA') for x in samples))
PY