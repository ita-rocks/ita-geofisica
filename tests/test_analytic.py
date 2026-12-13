"""ita.mag FFT operators, ASA, NSS and Euler against closed-form point dipoles (and Harmonica, when installed)."""
import numpy as np
import pytest

from ita import mag as M

INC, DEC = -28.53, -20.50
CELL, N = 50.0, 256
SRC = np.array([6400.0, 6350.0, -600.0])        # easting, northing, up (600 m below the observation plane)
MOM = 5e9                                        # A·m²


def unit(inc, dec):                              # (east, north, up)
    i, d = np.radians(inc), np.radians(dec)
    return np.array([np.cos(i) * np.sin(d), np.cos(i) * np.cos(d), -np.sin(i)])


def B(e, n, u, mdir):
    """Point-dipole field in nT: 100 · (3 (m·r) r / r^5 − m / r^3), μ0/4π = 1e-7 (SI) × 1e9 (nT)."""
    m = MOM * unit(*mdir); r = np.stack([e - SRC[0], n - SRC[1], u - SRC[2]]); rr = np.sqrt((r ** 2).sum(0))
    return 100 * (3 * np.tensordot(m, r, 1) * r / rr ** 5 - m[:, None, None] / rr ** 3)


def grids():
    x = np.arange(N) * CELL; y = (N - 1) * CELL - np.arange(N) * CELL      # row 0 = north
    E, Nn = np.meshgrid(x, y); return E, Nn, np.zeros_like(E)


def tmi(Bv):
    return np.tensordot(unit(INC, DEC), Bv, 1)


def rel(a, b, k=32):
    s = np.s_[k:-k, k:-k]; return float(np.sqrt(np.mean((a[s] - b[s]) ** 2)) / np.sqrt(np.mean(b[s] ** 2)))


@pytest.mark.parametrize('mdir', [(INC, DEC), (45.0, 60.0)])
def test_fft_derivatives_and_continuation(mdir):
    E, Nn, U = grids(); d = 0.5; T = tmi(B(E, Nn, U, mdir))
    S, dx, dy, dz = M.derivs(T, CELL)
    assert rel(dx, (tmi(B(E + d, Nn, U, mdir)) - tmi(B(E - d, Nn, U, mdir))) / (2 * d)) < 1e-3
    assert rel(dy, (tmi(B(E, Nn + d, U, mdir)) - tmi(B(E, Nn - d, U, mdir))) / (2 * d)) < 1e-3     # +y = north
    assert rel(dz, -(tmi(B(E, Nn, U + d, mdir)) - tmi(B(E, Nn, U - d, mdir))) / (2 * d)) < 1e-3    # +z = down
    up = M.apply_op(S, np.exp(-S['k'] * 100.0)) + S['mean']
    assert rel(up, tmi(B(E, Nn, U + 100.0, mdir))) < 1e-3


@pytest.mark.parametrize('mdir', [(INC, DEC), (45.0, 60.0), (-80.0, 170.0)])
def test_nss_equals_3m_over_r4_for_any_magnetisation(mdir):
    """For a point dipole NSS = 3 μ0 m / (4π r^4), independent of the magnetisation direction (Pilkington & Beiki 2013)."""
    E, Nn, U = grids(); T = tmi(B(E, Nn, U, mdir))
    mu = M.nss(T, CELL, INC, DEC)
    r = np.sqrt((E - SRC[0]) ** 2 + (Nn - SRC[1]) ** 2 + SRC[2] ** 2)
    assert rel(mu, 3 * 100 * MOM / r ** 4) < 2e-3
    i, j = np.unravel_index(np.argmax(mu), mu.shape)
    assert np.hypot(E[i, j] - SRC[0], Nn[i, j] - SRC[1]) <= CELL


def test_euler_si3_recovers_dipole_depth():
    E, Nn, U = grids(); T = tmi(B(E, Nn, U, (INC, DEC)))
    sol = M.euler(T, CELL, 0.0, (N - 1) * CELL, si=3.0, win=12, step=6, tol=0.05)
    near = sol[np.hypot(sol[:, 0] - SRC[0], sol[:, 1] - SRC[1]) < 300]
    assert len(near) >= 4
    assert abs(np.median(near[:, 2]) - 600.0) / 600.0 < 0.03


def test_against_harmonica_filters():
    hm = pytest.importorskip('harmonica'); xr = pytest.importorskip('xarray')
    E, Nn, U = grids(); T = tmi(B(E, Nn, U, (INC, DEC)))
    da = xr.DataArray(T[::-1], dims=('northing', 'easting'), coords=dict(northing=Nn[::-1, 0], easting=E[0]))
    pw = N // 3; m = float(da.mean())
    v = np.pad(da.values - m, pw, mode='symmetric')
    p = xr.DataArray(v, dims=da.dims, coords=dict(northing=Nn[-1, 0] + (np.arange(v.shape[0]) - pw) * CELL, easting=(np.arange(v.shape[1]) - pw) * CELL))
    cut = lambda g: np.asarray(g.values)[pw:pw + N, pw:pw + N][::-1]
    _, dx, dy, dz = M.derivs(T, CELL)
    assert rel(dx, cut(hm.derivative_easting(p, method='fft'))) < 1e-2
    assert rel(dy, cut(hm.derivative_northing(p, method='fft'))) < 1e-2
    assert rel(dz, -cut(hm.derivative_upward(p))) < 1e-2              # harmonica: +up; ita: +down
    S = M.spectrum(T, CELL)
    assert rel(M.apply_op(S, np.exp(-S['k'] * 100.0)) + S['mean'], cut(hm.upward_continuation(p, 100.0)) + m) < 1e-3
    asa = np.sqrt(dx ** 2 + dy ** 2 + dz ** 2)
    hd = [cut(hm.derivative_easting(p, method='fft')), cut(hm.derivative_northing(p, method='fft')), cut(hm.derivative_upward(p))]
    assert rel(asa, np.sqrt(sum(g ** 2 for g in hd))) < 1e-2


def test_despike_removes_spike_and_leaves_smooth_field():
    pytest.importorskip('scipy')
    E, Nn, U = grids(); T = tmi(B(E, Nn, U, (INC, DEC)))
    big = T * 40                                   # strong but smooth anomaly (thousands of nT)
    spk = big.copy(); spk[100, 60:66] += 90000.0; spk[101, 60:66] -= 20000.0
    clean, flag = M.despike(spk)
    assert flag[100, 60:66].all() and flag.sum() <= 40
    assert np.abs(clean[~flag] - spk[~flag]).max() == 0
    assert np.abs(clean[98:104, 58:68] - big[98:104, 58:68]).max() < 2000.0
    c2, f2 = M.despike(big)
    assert not f2.any() and np.array_equal(c2, big)
