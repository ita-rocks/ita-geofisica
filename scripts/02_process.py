"""Step 2: ita.mag on the AM-3069 grid (nT, 100 m): ASA, tilt of the ASA, NSS (+100 m), ASA without continuation,
Euler (SI = 2); validation against the SGB total-gradient grid (GT, nT/m).
Usage: python scripts/02_process.py <work dir> [--despike]
FFT in single precision (complex64, 2 workers), as used for the published numbers (fits 8 GB RAM);
scripts/check_fp64.py recomputes the maps in float64 (difference: see CROSSCHECK.md).
--despike: sensitivity run — removes the AM spike cluster (ita.mag.despike) before the FFT. Not part of the
pre-registered baseline; see CROSSCHECK.md §5.1."""
import gc, json, os, sys, time, types
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from ita import mag as M
from ita.baseline import euler_near, T_src2ll
WORK = sys.argv[1]; DESPIKE = '--despike' in sys.argv
RES = os.path.join(os.path.dirname(__file__), '..', 'results')
if True:   # same ita.mag code, FFT in complex64 (memory: 4096² grids in 8 GB)
    import scipy.fft as sfft

    class _NP(types.ModuleType):
        def __getattr__(self, k): return getattr(np, k)
    _np = _NP('np32')
    _np.fft = types.SimpleNamespace(fft2=lambda x: sfft.fft2(np.asarray(x, np.complex64), workers=2),
                                    ifft2=lambda x: sfft.ifft2(np.asarray(x, np.complex64), workers=2),
                                    fftfreq=lambda n, d=1.0: np.fft.fftfreq(n, d).astype(np.float32))
    M.np = _np
W = lambda f: os.path.join(WORK, f)
CR = (slice(0, 2650), slice(0, 2480)); CELL = 100.0; X0, Y0 = 183200.0, 8009100.0    # benchmark window; NW node
am = np.load(W('AM.npy'))[CR].astype(np.float64); gt = np.load(W('GT.npy'))[CR]
has = np.isfinite(am); ny, nx = am.shape
if DESPIKE:
    am, flag = M.despike(am); print('despike: replaced', int(flag.sum()), 'cells', flush=True)
_, T = M.nearest_fill(np.where(has, am, 0), has); T = T.astype(np.float32)
lon_c, lat_c = T_src2ll.transform(X0 + nx / 2 * CELL, Y0 - ny / 2 * CELL)
inc, dec = M.igrf_ID(lat_c, lon_c, 0.9, 2006.0)
print('IGRF-14 (DGRF) 2006.0 at window centre', round(lat_c, 3), round(lon_c, 3), 'I', round(inc, 2), 'D', round(dec, 2), flush=True)
t0 = time.time(); P = M.mag_products(T, CELL, inc=inc, dec=dec, d_up=100.0); print('mag_products', round(time.time() - t0, 1), 's', flush=True)
for k in ('asa', 'tiltasa', 'nss', 'dz'):
    a = P[k].astype(np.float32); a[~has] = np.nan; np.save(W('ita_' + k + '.npy'), a)
del P; gc.collect()
from scipy import ndimage
from scipy.stats import pearsonr, spearmanr
asa = np.load(W('ita_asa.npy')); core = ndimage.binary_erosion(has, iterations=20) & np.isfinite(gt)
a = asa[core].astype(np.float64); g = gt[core].astype(np.float64)
val = dict(n=int(core.sum()), cell_m=CELL, inc=inc, dec=dec, d_up=100.0,
           spearman=float(spearmanr(a, g).correlation), pearson=float(pearsonr(a, g).statistic), pearson_log=float(pearsonr(np.log(a), np.log(np.maximum(g, 1e-6))).statistic),
           rms_nT_m=float(np.sqrt(np.mean((a - g) ** 2))), bias_nT_m=float(np.mean(a - g)), median_ratio=float(np.median(a / np.maximum(g, 1e-9))),
           rms_rel_p99=float(np.sqrt(np.mean((a - g) ** 2)) / np.percentile(g, 99)), median_gt=float(np.median(g)), median_asa=float(np.median(a)))
s = float((a * g).sum() / (a * a).sum()); val['scale_fit'] = s; val['rms_after_scale_nT_m'] = float(np.sqrt(np.mean((s * a - g) ** 2)))
S = M.spectrum(T, CELL); dx = M.apply_op(S, 1j * S['kx']); dy = M.apply_op(S, 1j * S['ky']); dz = M.apply_op(S, S['k']); del S; gc.collect()
a0 = np.sqrt(dx ** 2 + dy ** 2 + dz ** 2).astype(np.float32); del dx, dy, dz; a0[~has] = np.nan; np.save(W('ita_asa_up0.npy'), a0)
b = a0[core].astype(np.float64)
val.update(up0_spearman=float(spearmanr(b, g).correlation), up0_pearson=float(pearsonr(b, g).statistic),
           up0_rms_nT_m=float(np.sqrt(np.mean((b - g) ** 2))), up0_median_ratio=float(np.median(b / np.maximum(g, 1e-9))))
t0 = time.time(); E = M.euler(T, CELL, X0, Y0, si=2.0, win=10, step=5, tol=0.15, mask=core, pre_up=200.0); print('euler', E.shape, round(time.time() - t0, 1), 's', flush=True)
np.save(W('euler_si2.npy'), E)
val['euler_n'] = int(len(E)); val['euler_depth_q_m'] = [float(q) for q in np.percentile(E[:, 2], [25, 50, 75])]
val['euler_near'] = euler_near(E)
print(json.dumps({k: v for k, v in val.items() if k != 'euler_near'}, indent=1), flush=True)
json.dump(val, open(W('validation.json'), 'w'), indent=1, ensure_ascii=False)
