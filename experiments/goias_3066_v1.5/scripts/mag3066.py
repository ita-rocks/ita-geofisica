"""Itá magnetic products (ita_mag.mag_products, same settings as 3069 process_grd.py: d_up = 100 m, IGRF 2006.0)
on the decoded MAG of 3066 (legend class mid-points in nT, a quantized proxy). Cross-check: Spearman of the Itá ASA
vs the SGB analytic-signal layer (SIGN, decoded rank). Usage: python -I mag3066.py <work dir> <ita code dir>"""
import sys, os, json, numpy as np
W, CODE = sys.argv[1:3]
sys.path.insert(0, CODE); import ita_mag as M
import types, scipy.fft as sfft
class _NP(types.ModuleType):
    def __getattr__(self, k): return getattr(np, k)
_fft = types.SimpleNamespace(fft2=lambda x: sfft.fft2(np.asarray(x, np.complex64), workers=2), ifft2=lambda x: sfft.ifft2(np.asarray(x, np.complex64), workers=2),
                             fftfreq=lambda n, d=1.0: np.fft.fftfreq(n, d).astype(np.float32))
_np = _NP('np32'); _np.fft = _fft; M.np = _np
from pyproj import Transformer
from scipy import ndimage
from scipy.stats import spearmanr
V = json.load(open(os.path.join(W, 'decode_validation.json'))); g = V['grid']
mag = np.load(os.path.join(W, 'MAG_nTproxy.npy')).astype(np.float64); has = np.isfinite(mag); ny, nx = mag.shape
_, T = M.nearest_fill(np.where(has, mag, 0), has); T = T.astype(np.float32)
lon_c, lat_c = Transformer.from_crs(g['crs'], 'EPSG:4326', always_xy=True).transform(g['x0'] + nx / 2 * 100, g['ytop'] - ny / 2 * 100)
inc, dec = M.igrf_ID(lat_c, lon_c, 0.9, 2006.0)
P = M.mag_products(T, 100.0, inc=inc, dec=dec, d_up=100.0)
for k in ('asa', 'tiltasa', 'nss'):
    a = np.asarray(P[k], np.float32); a[~has] = np.nan; np.save(os.path.join(W, 'ita_' + k + '.npy'), a)
sign = np.load(os.path.join(W, 'SIGN_cls.npy'))
core = ndimage.binary_erosion(has & np.isfinite(sign), iterations=20)
a = np.load(os.path.join(W, 'ita_asa.npy'))[core]; s = sign[core]
r = dict(inc=inc, dec=dec, lat_c=lat_c, lon_c=lon_c, n=int(core.sum()), spearman_itaASA_vs_SIGN=float(spearmanr(a, s).correlation))
sm = lambda x: ndimage.uniform_filter(np.where(np.isfinite(x), x, 0), 11)  # 1.1 km smoothed comparison
r['spearman_1km_smoothed'] = float(spearmanr(sm(np.load(os.path.join(W, 'ita_asa.npy')))[core], sm(sign)[core]).correlation)
V['ita_mag_products'] = r; json.dump(V, open(os.path.join(W, 'decode_validation.json'), 'w'), indent=1)
print(r)
