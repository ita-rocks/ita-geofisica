"""Independent cross-check of ita.mag against Harmonica 0.7 (FFT filters, Euler) and closed-form dipoles.
Usage: python scripts/crosscheck_harmonica.py <work dir of 01_grids.py> [out.json]   (needs harmonica, xarray)"""
import os, sys, json, warnings, numpy as np, xarray as xr, harmonica as hm
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..')); from ita import mag as M
from harmonica.filters._utils import apply_filter
OUT = {}
def met(a, ref, b=0):
    s = np.s_[b:a.shape[0] - b, b:a.shape[1] - b] if b else np.s_[:, :]
    a, r = np.asarray(a)[s].ravel(), np.asarray(ref)[s].ravel(); d = a - r
    return dict(corr=float(np.corrcoef(a, r)[0, 1]), rms_diff=float(np.sqrt(np.mean(d ** 2))), rms_rel=float(np.sqrt(np.mean(d ** 2)) / np.sqrt(np.mean(r ** 2))),
                max_abs_diff=float(np.abs(d).max()), max_rel=float(np.abs(d).max() / np.abs(r).max()))
def to_da(z_northdown, x0, ytop, cell):  # ita convention (row 0 = north) -> xarray (northing ascending)
    ny, nx = z_northdown.shape
    return xr.DataArray(z_northdown[::-1].astype(np.float64), dims=('northing', 'easting'),
                        coords=dict(northing=ytop - (ny - 1) * cell + np.arange(ny) * cell, easting=x0 + np.arange(nx) * cell))
nd = lambda da: np.asarray(da.values)[::-1]                    # back to row 0 = north
def hpad(da):
    pw = dict(easting=da.easting.size // 3, northing=da.northing.size // 3); m = float(da.mean())
    pe, pn = pw['easting'], pw['northing']; e, n_ = da.easting.values, da.northing.values; de, dn = e[1] - e[0], n_[1] - n_[0]
    v = np.pad(da.values - m, ((pn, pn), (pe, pe)), mode='symmetric')
    out = xr.DataArray(v, dims=('northing', 'easting'), coords=dict(northing=n_[0] + (np.arange(v.shape[0]) - pn) * dn, easting=e[0] + (np.arange(v.shape[1]) - pe) * de))
    return out, pw, m
def unpad(da, pw, ref): return da.isel(northing=slice(pw['northing'], pw['northing'] + ref.northing.size), easting=slice(pw['easting'], pw['easting'] + ref.easting.size))
def thetaf_inv_kernel(fft_grid, inc, dec):                     # 1/Θf in xrft frequency coords, (e, n, up) frame
    fn, fe, fd = M._dircos(inc, dec)
    dims = fft_grid.dims; ke = 2 * np.pi * fft_grid.coords[dims[1]]; kn = 2 * np.pi * fft_grid.coords[dims[0]]
    k = np.sqrt(ke ** 2 + kn ** 2); th = 1j * (fe * ke + fn * kn) + fd * k
    return xr.where(k > 0, 1 / th, 0)
def nss_from_tensor(T):  # T: dict of 6 components
    Mx = np.stack([np.stack([T['xx'], T['xy'], T['xz']], -1), np.stack([T['xy'], T['yy'], T['yz']], -1), np.stack([T['xz'], T['yz'], T['zz']], -1)], -2)
    l = np.linalg.eigvalsh(Mx); return np.sqrt(np.maximum(0, -l[..., 1] ** 2 - l[..., 2] * l[..., 0]))
def hm_nss(da, inc, dec):
    p, pw, m = hpad(da); phi = apply_filter(p, thetaf_inv_kernel, inc=inc, dec=dec)
    D = dict(x=lambda g: hm.derivative_easting(g, method='fft'), y=lambda g: hm.derivative_northing(g, method='fft'), z=hm.derivative_upward)
    T = {a + b: nd(unpad(D[b](D[a](phi)), pw, da)) for a, b in ('xx', 'xy', 'xz', 'yy', 'yz', 'zz')}
    return nss_from_tensor(T)

# ---------------------------------------------------------------- A. analytic dipoles
inc, dec = -28.53, -20.50; cell = 50.0; n = 256; x0, ytop = 0.0, (n - 1) * cell
E, N = np.meshgrid(x0 + np.arange(n) * cell, ytop - np.arange(n) * cell)
fn, fe, fd = M._dircos(inc, dec)
def dip_field(e, nn, u, mdir):
    src = ([6400.0], [6400.0], [-600.0]); mom = hm.magnetic_angles_to_vec(5e9, *mdir)
    be, bn, bu = hm.dipole_magnetic((e, nn, u), src, np.array(mom, float).reshape(3, 1), field='b'); return np.array([be, bn, bu])
A = {}
for case, mdir in (('induced', (inc, dec)), ('remanent_I+45_D+60', (45.0, 60.0))):
    Z = np.zeros_like(E); B0 = dip_field(E, N, Z, mdir); tmi = lambda B: fe * B[0] + fn * B[1] - fd * B[2]
    T0 = tmi(B0); dlt = 0.5
    dz_true = -(tmi(dip_field(E, N, Z + dlt, mdir)) - tmi(dip_field(E, N, Z - dlt, mdir))) / (2 * dlt)   # z down
    dx_true = (tmi(dip_field(E + dlt, N, Z, mdir)) - tmi(dip_field(E - dlt, N, Z, mdir))) / (2 * dlt)
    dy_true = (tmi(dip_field(E, N + dlt, Z, mdir)) - tmi(dip_field(E, N - dlt, Z, mdir))) / (2 * dlt)
    up_true = tmi(dip_field(E, N, Z + 100.0, mdir))
    Bp = {c: (dip_field(E + dlt * (c == 'x'), N + dlt * (c == 'y'), Z + dlt * (c == 'z'), mdir) - dip_field(E - dlt * (c == 'x'), N - dlt * (c == 'y'), Z - dlt * (c == 'z'), mdir)) / (2 * dlt) for c in 'xyz'}
    Tt = {a + b: Bp[a]['xyz'.index(b)] for a, b in ('xx', 'xy', 'xz', 'yy', 'yz', 'zz')}   # (e, n, up) frame
    nss_true = nss_from_tensor(Tt)
    r = np.sqrt((E - 6400) ** 2 + (N - 6400) ** 2 + 600 ** 2); nss_formula = 3 * 100 * 5e9 / r ** 4     # 3 μ0 m / (4π r^4), nT/m
    S, dx, dy, dz = M.derivs(T0, cell); up = M.apply_op(S, np.exp(-S['k'] * 100)) + S['mean']; nss_i = M.nss(T0, cell, inc, dec)
    da = to_da(T0, x0, ytop, cell); p, pw, m = hpad(da)
    h_dx = nd(unpad(hm.derivative_easting(p, method='fft'), pw, da)); h_dy = nd(unpad(hm.derivative_northing(p, method='fft'), pw, da))
    h_du = nd(unpad(hm.derivative_upward(p), pw, da)); h_up = nd(unpad(hm.upward_continuation(p, 100.0), pw, da)) + m; h_nss = hm_nss(da, inc, dec)
    b = 32
    A[case] = dict(
        ita=dict(dx=met(dx, dx_true, b), dy=met(dy, dy_true, b), dz=met(dz, dz_true, b), up100=met(up, up_true, b), asa=met(np.sqrt(dx**2+dy**2+dz**2), np.sqrt(dx_true**2+dy_true**2+dz_true**2), b), nss=met(nss_i, nss_true, b)),
        harmonica=dict(dx=met(h_dx, dx_true, b), dy=met(h_dy, dy_true, b), dz=met(-h_du, dz_true, b), up100=met(h_up, up_true, b), nss=met(h_nss, nss_true, b)),
        nss_true_vs_formula_3m_over_r4=met(nss_true, nss_formula, b), nss_peak_offset_m=float(np.hypot(*(np.array(np.unravel_index(np.argmax(nss_i), nss_i.shape)) - [128, 128])) * cell),
        asa_peak_offset_m=float(np.hypot(*(np.array(np.unravel_index(np.argmax(dx**2+dy**2+dz**2), dz.shape)) - [128, 128])) * cell))
    print('A', case, json.dumps({k: ({kk: round(vv['rms_rel'], 5) for kk, vv in v.items()} if isinstance(v, dict) and 'dx' in v else v) for k, v in A[case].items()}), flush=True)
OUT['analytic_dipole'] = A

# ---------------------------------------------------------------- B. real AM crop (Araxá–Tapira)
am = np.load(os.path.join(sys.argv[1], 'AM.npy')); R0, C0, NN = 1660, 1000, 512
T = am[R0:R0 + NN, C0:C0 + NN].astype(np.float64); assert np.isfinite(T).all()
cx0, cytop = 183200.0 + C0 * 100, 8009100.0 - R0 * 100; I, D = -28.533470764639766, -20.503239797283182
S, dx, dy, dz = M.derivs(T, 100.0); up = M.apply_op(S, np.exp(-S['k'] * 100)) + S['mean']
P = M.mag_products(T, 100.0, inc=I, dec=D, d_up=100.0); nss0 = M.nss(T, 100.0, I, D)
da = to_da(T, cx0, cytop, 100.0); p, pw, m = hpad(da); U = lambda g: nd(unpad(g, pw, da))
h_up = U(hm.upward_continuation(p, 100.0)) + m
h_dx_fft, h_dy_fft, h_du = U(hm.derivative_easting(p, method='fft')), U(hm.derivative_northing(p, method='fft')), U(hm.derivative_upward(p))
h_dx_fd, h_dy_fd = U(hm.derivative_easting(p)), U(hm.derivative_northing(p))
h_tga = U(hm.total_gradient_amplitude(p))
pu = hm.upward_continuation(p, 100.0); h_tga_up = U(hm.total_gradient_amplitude(pu))
h_tga_up_fft = np.sqrt(U(hm.derivative_easting(pu, method='fft')) ** 2 + U(hm.derivative_northing(pu, method='fft')) ** 2 + U(hm.derivative_upward(pu)) ** 2)
h_tilt_tmi = U(hm.tilt_angle(p)); tilt_tmi = np.arctan2(dz, np.hypot(dx, dy))
# tilt of the ASA (Itá convention: ASA of the +100 m field, then e^{-|k|100} before derivatives)
ad = to_da(h_tga_up_fft, cx0, cytop, 100.0); pa, pwa, ma = hpad(ad); h_tiltasa = nd(unpad(hm.tilt_angle(hm.upward_continuation(pa, 100.0)), pwa, ad))
h_nss0 = hm_nss(da, I, D); h_nss_up = hm_nss(to_da(h_up, cx0, cytop, 100.0), I, D)
b = 64
OUT['real_crop'] = dict(crop=dict(rows=[R0, R0 + NN], cols=[C0, C0 + NN], cell_m=100, border_excluded_cells=b, note='AM-3069 nT; Araxá and Tapira inside'), rows={
    'upward continuation +100 m (nT)': met(up, h_up, b),
    'd/dx east, FFT (nT/m)': met(dx, h_dx_fft, b), 'd/dy north, FFT (nT/m)': met(dy, h_dy_fft, b),
    'd/dz (ita, z down) vs -harmonica d/dup (nT/m)': met(dz, -h_du, b),
    'd/dx east, harmonica finite-diff (nT/m)': met(dx, h_dx_fd, b), 'd/dy north, harmonica finite-diff (nT/m)': met(dy, h_dy_fd, b),
    'ASA d_up=0 vs harmonica TGA default (FD horiz.)': met(np.sqrt(dx**2+dy**2+dz**2), h_tga, b),
    'ASA +100 m (ita mag_products) vs harmonica TGA of +100 m field, FFT': met(P['asa'], h_tga_up_fft, b),
    'ASA +100 m (ita mag_products) vs harmonica TGA of +100 m field, default': met(P['asa'], h_tga_up, b),
    'tilt of TMI (rad), ita vs -harmonica tilt_angle': met(tilt_tmi, -h_tilt_tmi, b),
    'tilt of ASA (rad), ita mag_products vs harmonica-built': met(P['tiltasa'], -h_tiltasa, b),
    'NSS d_up=0 (nT/m) vs harmonica-derived tensor': met(nss0, h_nss0, b),
    'NSS +100 m (ita mag_products) vs harmonica-derived tensor': met(P['nss'], h_nss_up, b)})
for k, v in OUT['real_crop']['rows'].items(): print('B', k, {kk: round(vv, 5) for kk, vv in v.items()}, flush=True)

# ---------------------------------------------------------------- C. Euler SI = 2, identical windows
Ei = M.euler(T, 100.0, cx0, cytop, si=2.0, win=10, step=5, tol=0.15, pre_up=200.0)
pu2 = hm.upward_continuation(p, 200.0); Tu = U(pu2) + m
ge, gn, gu = U(hm.derivative_easting(pu2)), U(hm.derivative_northing(pu2)), U(hm.derivative_upward(pu2))
ge2, gn2 = U(hm.derivative_easting(pu2, method='fft')), U(hm.derivative_northing(pu2, method='fft'))
X = cx0 + np.arange(NN) * 100.0; Y = cytop - np.arange(NN) * 100.0; XX, YY = np.meshgrid(X, Y)
def hm_euler(gx, gy):
    sols = {}
    for j in range(0, NN - 10 + 1, 5):
        for i in range(0, NN - 10 + 1, 5):
            s = np.s_[j:j + 10, i:i + 10]; ed = hm.EulerDeconvolution(structural_index=2)
            ed.fit((XX[s], YY[s], np.full((10, 10), 200.0)), (Tu[s], gx[s], gy[s], gu[s]))
            z0 = -ed.location_[2]; sz = float(np.sqrt(max(0, ed.covariance_[2, 2]))); xc, yc = X[i + 5], Y[j + 5]
            ok = z0 > 0 and sz / z0 <= 0.15 and abs(ed.location_[0] - xc) <= 500 and abs(ed.location_[1] - yc) <= 500
            sols[(i + 5, j + 5)] = (ed.location_[0], ed.location_[1], z0, ok)
    return sols
eu = {}
for tag, (gx, gy) in (('harmonica default (FD horizontal, FFT vertical)', (ge, gn)), ('harmonica all-FFT', (ge2, gn2))):
    H = hm_euler(gx, gy); acc = {k for k, v in H.items() if v[3]}; ita = {(int(r[5]), int(r[6])): r for r in Ei}
    both = sorted(acc & set(ita)); zi = np.array([ita[k][2] for k in both]); zh = np.array([H[k][2] for k in both])
    dxy = np.array([np.hypot(ita[k][0] - H[k][0], ita[k][1] - H[k][1]) for k in both])
    eu[tag] = dict(n_windows=len(H), accepted_ita=len(ita), accepted_harmonica=len(acc), accepted_both=len(both),
                   jaccard=len(both) / max(1, len(acc | set(ita))), depth_corr=float(np.corrcoef(zi, zh)[0, 1]),
                   depth_median_ita_m=float(np.median(zi)), depth_median_hm_m=float(np.median(zh)),
                   depth_median_abs_rel_diff=float(np.median(np.abs(zi - zh) / zh)), depth_p95_abs_rel_diff=float(np.percentile(np.abs(zi - zh) / zh, 95)),
                   xy_median_diff_m=float(np.median(dxy)))
    print('C', tag, eu[tag], flush=True)
OUT['euler_si2'] = eu
json.dump(OUT, open(sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(__file__), '..', 'results', 'crosscheck.json'), 'w'), indent=1, ensure_ascii=False)
