#!/usr/bin/env python3
# 30_run_feems.py  FEEMS 有效迁移面：CV 选 lambda -> 拟合 -> 出图/出表
import sys, os, pickle
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from sklearn.impute import SimpleImputer
sys.path.insert(0, os.path.dirname(os.path.abspath(sys.argv[0])))
try:
    from pandas_plink import read_plink
except Exception:
    read_plink = None
from feems_io import read_bed
from feems.utils import prepare_graph_inputs
from feems.cross_validation import run_cv
from feems import SpatialGraph

BASE = '/home/USER/chiyanzunchuli/genomic/37_ME_bu/feems'
GRID = sys.argv[1] if len(sys.argv) > 1 else 'grid_250.shp'
NLAMB = int(sys.argv[2]) if len(sys.argv) > 2 else 10
FOLDS = int(sys.argv[3]) if len(sys.argv) > 3 else 5
TAG = sys.argv[4] if len(sys.argv) > 4 else 'main'

print('reading plink...', flush=True)
if read_plink is not None:
    bim, fam, G = read_plink(BASE + '/feems118')
    G = np.array(G, dtype=float)
else:
    bim, fam, G = read_bed(BASE + '/feems118')
coord = np.loadtxt(BASE + '/feems118.coord')
gen = np.array(G, dtype=float).T          # samples x snps
imp = SimpleImputer(missing_values=np.nan, strategy='mean')
gen = imp.fit_transform(gen)
print('genotypes', gen.shape, flush=True)

from importlib import resources
BUFFER = float(os.environ.get('FEEMS_BUFFER', '4'))
grid_path = str(resources.files('feems') / 'data' / GRID)
print('preparing graph with', grid_path, 'buffer', BUFFER, flush=True)
outer, edges, grid, _ = prepare_graph_inputs(coord=coord, ggrid=grid_path,
                                             translated=False, buffer=BUFFER, outer=None)
sp = SpatialGraph(gen, coord, grid, edges, scale_snps=True)
print('graph nodes', sp.number_of_nodes(), 'edges', sp.number_of_edges(), flush=True)

LMIN = float(os.environ.get('FEEMS_LMIN', '0.01'))
LMAX = float(os.environ.get('FEEMS_LMAX', '100'))
lamb_grid = np.geomspace(LMIN, LMAX, NLAMB, endpoint=True)[::-1]
print('running CV over', lamb_grid, flush=True)
cv = run_cv(sp, lamb_grid, n_folds=FOLDS, factr=1e10, outer_verbose=True)
np.save(BASE + '/cv_%s.npy' % TAG, cv)
mean = cv.mean(axis=(0, 2)) if cv.ndim == 3 else cv.mean(axis=0)
lamb_cv = float(lamb_grid[int(np.argmin(mean))])
with open(BASE + '/cv_%s.tsv' % TAG, 'w') as f:
    f.write('lambda\tmean_cv_err\n')
    for l, e in zip(lamb_grid, mean):
        f.write('%.6g\t%.6f\n' % (l, e))
print('lambda_CV =', lamb_cv, flush=True)

print('fitting...', flush=True)
sp.fit(lamb=lamb_cv, factr=1e7, maxiter=15000, optimize_q=None)
w = np.array(sp.w, dtype=float)
m = np.exp(w)
rel = m / m.mean()
w = np.log10(rel)          # 相对平均迁移率的 log10
print('relative log10(m): min %.3f mean %.3f max %.3f' % (w.min(), w.mean(), w.max()), flush=True)

pos = dict((n, d['pos']) for n, d in sp.nodes(data=True))
segs, vals = [], []
for i, (u, v) in enumerate(sp.edges()):
    p, q = pos[u], pos[v]
    segs.append([(p[1], p[0]), (q[1], q[0])])   # lon, lat
    vals.append(w[i])
vals = np.array(vals)
with open(BASE + '/edges_%s.tsv' % TAG, 'w') as f:
    f.write('lon1\tlat1\tlon2\tlat2\tlog10m\n')
    for s, v in zip(segs, vals):
        f.write('%.5f\t%.5f\t%.5f\t%.5f\t%.5f\n' % (s[0][0], s[0][1], s[1][0], s[1][1], v))

vmax = np.percentile(np.abs(vals), 95)
fig, ax = plt.subplots(figsize=(7, 6), dpi=300)
lc = LineCollection(segs, array=vals, cmap='RdBu_r', linewidths=0.45, alpha=0.85)
lc.set_clim(-vmax, vmax)
ax.add_collection(lc)
ax.scatter(coord[:, 0], coord[:, 1], s=8, c='k', zorder=3)
ax.set_xlim(coord[:, 0].min() - 3, coord[:, 0].max() + 3)
ax.set_ylim(coord[:, 1].min() - 2, coord[:, 1].max() + 2)
ax.set_xlabel('Longitude'); ax.set_ylabel('Latitude')
cb = fig.colorbar(lc, ax=ax, shrink=0.8)
cb.set_label('log10 relative migration rate')
ax.set_title('FEEMS  lambda=%.3g' % lamb_cv)
fig.tight_layout()
fig.savefig(BASE + '/surface_%s.png' % TAG, dpi=300)
fig.savefig(BASE + '/surface_%s.pdf' % TAG)
print('figures saved', flush=True)
with open(BASE + '/fit_%s.pkl' % TAG, 'wb') as f:
    pickle.dump({'lamb_cv': lamb_cv, 'cv': cv, 'w': w, 'lamb_grid': lamb_grid,
                 'n_nodes': sp.number_of_nodes(), 'n_edges': sp.number_of_edges()}, f)
print('FEEMS_DONE', TAG, flush=True)
