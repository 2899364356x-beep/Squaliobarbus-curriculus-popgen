#!/usr/bin/env python3
# 36_replot_edges.py 从 edges tsv 重绘迁移面（修正经纬顺序）
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

base = '/home/USER/chiyanzunchuli/genomic/37_ME_bu/feems'
tag = sys.argv[1] if len(sys.argv) > 1 else 'main'
d = np.loadtxt('%s/edges_%s.tsv' % (base, tag), skiprows=1)
# 原脚本写出顺序为 (lat, lon)，这里按 lat/lon 还原：x=lon, y=lat
x1, y1, x2, y2, w = d[:, 1], d[:, 0], d[:, 3], d[:, 2], d[:, 4]
segs = [[(a, b), (c, e)] for a, b, c, e in zip(x1, y1, x2, y2)]
coord = np.loadtxt('%s/feems118.coord' % base)
vmax = np.percentile(np.abs(w), 95)
fig, ax = plt.subplots(figsize=(7, 6), dpi=300)
lc = LineCollection(segs, array=w, cmap='RdBu_r', linewidths=0.6, alpha=0.9)
lc.set_clim(-vmax, vmax)
ax.add_collection(lc)
ax.scatter(coord[:, 0], coord[:, 1], s=10, c='k', zorder=3)
ax.set_xlim(coord[:, 0].min() - 2, coord[:, 0].max() + 2)
ax.set_ylim(coord[:, 1].min() - 2, coord[:, 1].max() + 2)
ax.set_xlabel('Longitude'); ax.set_ylabel('Latitude')
cb = fig.colorbar(lc, ax=ax, shrink=0.8)
cb.set_label('log10 relative migration rate')
fig.tight_layout()
fig.savefig('%s/surface_%s_fix.png' % (base, tag), dpi=300)
fig.savefig('%s/surface_%s_fix.pdf' % (base, tag))
print('replot ok', len(segs), 'edges')
