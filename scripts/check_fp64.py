"""Precision check: recompute ASA, ASA (no continuation), NSS and tilt of the ASA in float64 (memory-lean) and compare
with the single-precision maps of 02_process.py. Writes <out dir>/ita_*.npy; run 03_baseline.py on <out dir> to compare S.
Usage: python scripts/check_fp64.py <work dir of 02_process.py> <out dir>"""
import os, sys, gc, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..')); from ita import mag as M
D, O = sys.argv[1].rstrip('/') + '/', sys.argv[2].rstrip('/') + '/'
os.makedirs(O, exist_ok=True)
for f in ('AM.npy', 'GT.npy'):
    if not os.path.exists(O + f): os.symlink(os.path.abspath(D + f), O + f)
CR = (slice(0, 2650), slice(0, 2480)); CELL = 100.0
am = np.load(D + 'AM.npy')[CR].astype(np.float64); has = np.isfinite(am)
_, T = M.nearest_fill(np.where(has, am, 0), has); T = T.astype(np.float64); del am
v = json.load(open(D + 'validation.json')); inc, dec = v['inc'], v['dec']
S = M.spectrum(T, CELL)
def op(mult): r = M.apply_op(S, mult); gc.collect(); return r
dx, dy, dz = op(1j * S['kx']), op(1j * S['ky']), op(S['k'] + 0j)
a0 = np.sqrt(dx**2 + dy**2 + dz**2); del dx, dy, dz
w = np.exp(-S['k'] * 100.0)
dx, dy, dz = op(1j * S['kx'] * w), op(1j * S['ky'] * w), op(S['k'] * w)
asa = np.sqrt(dx**2 + dy**2 + dz**2); del dx, dy, dz
Tf = op(w + 0j) + S['mean']; del S, w; gc.collect()
SA = M.spectrum(asa, CELL); wa = np.exp(-SA['k'] * 100.0)
ax, ay, az = M.apply_op(SA, 1j * SA['kx'] * wa), M.apply_op(SA, 1j * SA['ky'] * wa), M.apply_op(SA, SA['k'] * wa)
tilt = np.arctan2(az, np.hypot(ax, ay)); del SA, wa, ax, ay, az; gc.collect()
G = M.gradient_tensor(Tf, CELL, inc, dec); del Tf; gc.collect()
nss = np.empty_like(asa)
for i0 in range(0, asa.shape[0], 200):
    s = slice(i0, i0 + 200)
    Mx = np.stack([np.stack([G['xx'][s], G['xy'][s], G['xz'][s]], -1), np.stack([G['xy'][s], G['yy'][s], G['yz'][s]], -1), np.stack([G['xz'][s], G['yz'][s], G['zz'][s]], -1)], -2)
    l = np.linalg.eigvalsh(Mx); nss[s] = np.sqrt(np.maximum(0, -l[..., 1]**2 - l[..., 2] * l[..., 0]))
del G
out = {}
for k, v in (('ita_asa', asa), ('ita_asa_up0', a0), ('ita_nss', nss), ('ita_tiltasa', tilt)):
    v = v.astype(np.float32); v[~has] = np.nan; np.save(O + k + '.npy', v)
    p = np.load(D + k + '.npy'); f = np.isfinite(p)
    d = np.abs(v[f].astype(np.float64) - p[f]); out[k] = dict(max_abs=float(d.max()), max_rel_to_p99=float(d.max() / np.percentile(np.abs(p[f]), 99)), rms_rel=float(np.sqrt(np.mean(d**2)) / np.sqrt(np.mean(p[f].astype(np.float64)**2))))
    print(k, out[k], flush=True)
json.dump(out, open(O + 'fp64_vs_fp32.json', 'w'), indent=1)
