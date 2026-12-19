#!/bin/bash
# 29_prep_feems.sh 生成 FEEMS 输入：118 尾 bed 面板 + 个体坐标文件（lon lat）
set -e
ROOT=$HOME/chiyanzunchuli/genomic
OUT=$ROOT/37_ME_bu/feems
PLINK=$HOME/chiyanzunchuli/ruanjian/popgen_env/bin/plink
mkdir -p $OUT; cd $OUT
if [ ! -s feems118.fam ]; then
$PLINK --bfile $ROOT/35_subset118/plink/prune118int \
       --maf 0.05 --geno 0.1 --thin-count 30000 \
       --allow-extra-chr --allow-no-sex --make-bed --out feems118 > plink.log 2>&1
fi
echo "SNP=$(wc -l < feems118.bim) IND=$(wc -l < feems118.fam)"
python3 - <<'PY'
import re, csv
coords = {}
with open('/home/USER/chiyanzunchuli/genomic/13.环境变量与采样地图/sample_coords.txt') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        coords[row['site'].replace('-', '_')] = (float(row['lon']), float(row['lat']))
ids = [l.split()[1] for l in open('feems118.fam')]
rows = []
for i in ids:
    site = re.sub('[0-9]+$', '', i).replace('-', '_')
    if site not in coords:
        raise SystemExit('no coord for %s (site %s)' % (i, site))
    lon, lat = coords[site]
    rows.append((lon, lat, site))
with open('feems118.coord', 'w') as f:
    for lon, lat, _ in rows:
        f.write('%.6f\t%.6f\n' % (lon, lat))
print('coord rows', len(rows), 'sites', len(set(r[2] for r in rows)))
PY
head -3 feems118.coord
echo PREP_FEEMS_DONE
