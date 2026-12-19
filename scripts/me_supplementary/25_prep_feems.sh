#!/bin/bash
# 25_prep_feems.sh 生成 FEEMS 输入：SNP 稀疏化 + VCF + 个体坐标 + 凸包多边形
set -e
ROOT=$HOME/chiyanzunchuli/genomic
OUT=$ROOT/37_ME_bu/feems
PLINK=$HOME/chiyanzunchuli/ruanjian/popgen_env/bin/plink
mkdir -p $OUT
cd $OUT

# 118 尾 LD 剪枝面板 -> 随机稀疏到 4 万 SNP -> VCF
$PLINK --bfile $ROOT/35_subset118/plink/prune118int \
       --maf 0.05 --geno 0.1 --thin-count 40000 \
       --allow-extra-chr --allow-no-sex \
       --recode vcf-iid --out feems118 > plink.log 2>&1
echo "VCF_SNP=$(grep -vc '^#' feems118.vcf)  VCF_IND=$(grep -v '^#' feems118.vcf | head -1 | awk '{print NF-9}')"

# 坐标：site -> lon/lat
python3 - <<'PY'
import re, csv
coords = {}
with open('/home/USER/chiyanzunchuli/genomic/13.环境变量与采样地图/sample_coords.txt') as f:
    r = csv.DictReader(f, delimiter='\t')
    for row in r:
        coords[row['site']] = (float(row['lat']), float(row['lon']))
ids = []
with open('feems118.vcf') as f:
    for line in f:
        if line.startswith('#CHROM'):
            ids = line.rstrip('\n').split('\t')[9:]
            break
rows = []
for i in ids:
    site = re.sub('[0-9]+$', '', i).replace('CJ_', 'CJ-').replace('HH_', 'HH-').replace('HHu_', 'HHu-').replace('YJ_','YJ-')
    # 站点名统一为 sample_coords 里的写法
    site = site.replace('_', '-')
    if site not in coords:
        cand = [k for k in coords if k.replace('-', '') == site.replace('-', '')]
        site = cand[0] if cand else None
    if site is None:
        raise SystemExit('no coord for %s' % i)
    lat, lon = coords[site]
    rows.append((i, lat, lon, site))
with open('individuals.txt', 'w') as f:
    for r in rows:
        f.write('%.6f\t%.6f\t%s\n' % (r[1], r[2], r[0]))   # lat lon id
print('individuals', len(rows), 'sites', len(set(r[3] for r in rows)))
PY

# 凸包 + 0.3 度缓冲作为外边界
$HOME/miniforge3/envs/feems_env3/bin/python - <<'PY'
import numpy as np, json
from shapely.geometry import MultiPoint
from shapely.ops import unary_union
pts = []
for line in open('individuals.txt'):
    lat, lon, i = line.split()
    pts.append((float(lon), float(lat)))
hull = MultiPoint(pts).convex_hull.buffer(0.35)
json.dump({'type':'Feature','properties':{},'geometry':json.loads(json.dumps(hull.__geo_interface__))},
          open('outer.json','w'))
print('hull bounds', [round(x,3) for x in hull.bounds])
PY
echo PREP_FEEMS_DONE
