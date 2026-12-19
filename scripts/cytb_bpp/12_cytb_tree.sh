#!/bin/bash
# 12_cytb_tree.sh  Cytb ML 树（GTR+F+G4, UFBoot 1000, 外类群中华鲟）
set -uo pipefail
W=$HOME/chiyanzunchuli/genomic/38_cytb_tree
IQ=$HOME/chiyanzunchuli/ruanjian/iqtree-2.2.2.6-Linux/bin/iqtree2
cd $W/out
$IQ -s $W/data/cytb_tree/cytb_all.phy -st DNA -m GTR+F+G4 -B 1000 -T 2 \
    -o Acipenser_sinensis --prefix cytb_ml -redo > $W/logs/12_cytb_iqtree.log 2>&1
echo CYTBTREE_DONE
tail -5 $W/logs/12_cytb_iqtree.log