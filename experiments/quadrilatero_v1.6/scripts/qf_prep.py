"""QF benchmark (addendum v1.6) — step 1: grids. No labels used.
Reads the Codemig Área 2 Geosoft grids (62.5 m, Córrego Alegre / UTM 23S = EPSG:22523, CM 45 W, per RF_Area2.pdf §2.2.8),
resamples each to a common 100 m node grid (bilinear, mask by nearest node; ita.mag.resample_to), and computes the Itá
magnetic products from the resampled Mag (ita.mag.mag_products, d_up = 100 m, complex64 FFT as scripts/02_process.py;
IGRF-14 inc/dec at the grid centre, h = 0.9 km, epoch 2000.8 = middle of the Aug-2000..Mar-2001 survey).
Usage: python -I qf_prep.py <in dir> <repo dir> <work dir>"""
import json, os, sys, time, types
import numpy as np
IN, REPO, W = sys.argv[1:4]
sys.path.insert(0, REPO)
from ita.geosoft_grd import read_grd
from ita import mag as M
import scipy.fft as sfft


class _NP(types.ModuleType):
    def __getattr__(self, k): return getattr(np, k)


_np = _NP('np32')
_np.fft = types.SimpleNamespace(fft2=lambda x: sfft.fft2(np.asarray(x, np.complex64), workers=2),
                                ifft2=lambda x: sfft.ifft2(np.asarray(x, np.complex64), workers=2),
                                fftfreq=lambda n, d=1.0: np.fft.fftfreq(n, d).astype(np.float32))
t0 = time.time(); log = lambda *a: print(f'[{time.time()-t0:6.0f}s]', *a, flush=True)
os.makedirs(W, exist_ok=True)
FILES = {'SIGN': 'SIGN.GRD', 'MAG': 'Mag.grd', 'TH': 'Th_PPM.grd', 'K': 'K_PERC.grd', 'U': 'U_PPM.grd', 'MDT': 'MDT.grd'}
CELL = 100.0
G = {}
for k, f in FILES.items():
    g = read_grd(os.path.join(IN, f)); assert abs(g['dx'] - g['dy']) < 1e-9
    g['ytop'] = g['y0'] + (g['ny'] - 1) * g['dy']; G[k] = g
    z = g['z']; log(k, f, 'nx', g['nx'], 'ny', g['ny'], 'cell', g['dx'], 'x0', g['x0'], 'ytop', g['ytop'], 'comp', g['comp'],
                    'finite', int(np.isfinite(z).sum()), 'range', float(np.nanmin(z)), float(np.nanmax(z)))
xmin = min(g['x0'] for g in G.values()); xmax = max(g['x0'] + (g['nx'] - 1) * g['dx'] for g in G.values())
ymin = min(g['y0'] for g in G.values()); ymax = max(g['ytop'] for g in G.values())
X0 = np.ceil(xmin / CELL) * CELL; YT = np.floor(ymax / CELL) * CELL
NX = int((xmax - X0) // CELL) + 1; NY = int((YT - ymin) // CELL) + 1
log('common grid EPSG:22523', 'x0', X0, 'ytop', YT, 'nx', NX, 'ny', NY)
L = {}
for k, g in G.items():
    src = dict(x0=g['x0'], y0=g['ytop'], cell=g['dx'], nx=g['nx'], ny=g['ny'], mask=np.isfinite(g['z']))
    v, m = M.resample_to(src, np.where(np.isfinite(g['z']), g['z'], 0.0).astype(np.float64), X0, YT, NX, NY, CELL)
    L[k] = v.astype(np.float32); np.save(os.path.join(W, k + '.npy'), L[k]); log(k, 'resampled finite', int(m.sum()))
del G
# FFT window: ita.mag pads by 15 % and rounds up to a power of two; > 3150 columns would need an 8192-wide FFT that
# does not fit in 8 GB. The Mag data span columns 5..3168, so the FFT window is the 3148 columns centred on them;
# cells outside it get no NSS/tilt and leave the valid mask (a ~0.7 km sliver at the far W and E edges).
hasM = np.isfinite(L['MAG']); cols = np.where(hasM.any(0))[0]; NW = 3148
J0 = int(max(0, (cols.min() + cols.max() + 1) // 2 - NW // 2)); J1 = J0 + NW
log('FFT window columns', J0, J1, 'Mag columns', int(cols.min()), int(cols.max()), 'Mag cells lost', int(hasM.sum() - hasM[:, J0:J1].sum()))
has = hasM[:, J0:J1]
_, T = M.nearest_fill(np.where(has, L['MAG'][:, J0:J1], 0), has); T = T.astype(np.float32)
from pyproj import Transformer
lon_c, lat_c = Transformer.from_crs('EPSG:22523', 'EPSG:4326', always_xy=True).transform(X0 + NX / 2 * CELL, YT - NY / 2 * CELL)
inc, dec = M.igrf_ID(lat_c, lon_c, 0.9, 2000.8)
log('IGRF 2000.8 at centre', round(lat_c, 3), round(lon_c, 3), 'I', round(inc, 2), 'D', round(dec, 2))
M.np = _np
P = M.mag_products(T, CELL, inc=inc, dec=dec, d_up=100.0)
for k in ('asa', 'tiltasa', 'nss'):
    a = np.full((NY, NX), np.nan, np.float32); a[:, J0:J1] = P[k]; a[~hasM] = np.nan; a[:, :J0] = np.nan; a[:, J1:] = np.nan; np.save(os.path.join(W, 'ita_' + k + '.npy'), a)
    log(k, 'finite', int(np.isfinite(a).sum()), 'range', float(np.nanmin(a)), float(np.nanmax(a)))
del P
from scipy.stats import spearmanr
from scipy import ndimage
core = ndimage.binary_erosion(np.isfinite(np.load(os.path.join(W, 'ita_asa.npy'))) & np.isfinite(L['SIGN']), iterations=20)
rho = float(spearmanr(np.load(os.path.join(W, 'ita_asa.npy'))[core][::7], L['SIGN'][core][::7]).correlation)
valid = np.ones((NY, NX), bool)
for k in FILES:
    valid &= np.isfinite(L[k])
for k in ('ita_nss', 'ita_tiltasa'):
    valid &= np.isfinite(np.load(os.path.join(W, k + '.npy')))
np.save(os.path.join(W, 'valid.npy'), valid)
lon, lat = Transformer.from_crs('EPSG:22523', 'EPSG:4326', always_xy=True).transform(
    *np.meshgrid(X0 + np.arange(NX) * CELL, YT - np.arange(NY) * CELL))
meta = dict(crs='EPSG:22523', x0=X0, ytop=YT, nx=NX, ny=NY, cell=CELL, valid_cells=int(valid.sum()), valid_km2=float(valid.sum() * 0.01),
            lon_range=[float(lon[valid].min()), float(lon[valid].max())], lat_range=[float(lat[valid].min()), float(lat[valid].max())],
            fft_cols=[J0, J1], igrf=dict(epoch=2000.8, h_km=0.9, inc=inc, dec=dec, lat_c=lat_c, lon_c=lon_c), d_up=100.0,
            spearman_itaASA_vs_SIGN=rho, n_core=int(core.sum()))
json.dump(meta, open(os.path.join(W, 'grid.json'), 'w'), indent=1); log(meta)
