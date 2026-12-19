#!/bin/bash
set -o pipefail
SF=/home/USER/chiyanzunchuli/ruanjian/popgen_env/share/snpeff-5.4.0c-0
W=/home/USER/chiyanzunchuli/genomic/37_ME_bu
export PATH=/home/USER/chiyanzunchuli/ruanjian/popgen_env/bin:$PATH
mkdir -p $W/logs
# 清掉上次残留的坏库
rm -f $SF/data/curriculus/snpEffectPredictor.bin
echo "build start $(date)"
java -Xmx6g -jar $SF/snpEff.jar build -gff3 -noCheckCds -noCheckProtein -v curriculus \
  > $W/logs/08_snpeff_build.log 2>&1
echo "exit=$?"
tail -8 $W/logs/08_snpeff_build.log
ls -la $SF/data/curriculus/
