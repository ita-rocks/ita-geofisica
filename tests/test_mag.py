"""pytest para ita.mag: verificações analíticas e de pipeline (mesmas do autoteste de referência)."""
import math
import os

import numpy as np
import pytest

from ita import mag as im


def test_utm_against_pyproj():
    pyproj = pytest.importorskip("pyproj")
    t = pyproj.Transformer.from_crs(4674, 31983, always_xy=True)
    lat = np.array([-17.8, -18.5, -19.65, -20.3, -19.0])
    lon = np.array([-48.2, -47.37, -46.94, -45.0, -46.0])
    E, N = im.ll2utm(lat, lon)
    E2, N2 = t.transform(lon, lat)
    assert np.max(np.hypot(E - E2, N - N2)) < 0.005
    la, lo = im.utm2ll(E, N)
    assert np.max(np.abs(la - lat)) < 1e-9 and np.max(np.abs(lo - lon)) < 1e-9


def test_sad69_shift_is_tens_of_metres():
    la, lo = im.sad69_to_sirgas(np.array([-19.65]), np.array([-46.94]))
    E1, N1 = im.ll2utm(np.array([-19.65]), np.array([-46.94]))
    E2, N2 = im.ll2utm(la, lo)
    d = float(np.hypot(E2 - E1, N2 - N1)[0])
    assert 30 < d < 80  # translação de ~(−67, +4, −38) m


def test_igrf_literature():
    F = im.igrf_F(np.array([-18.93]), np.array([-46.85]), np.array([0.8]), np.array([2005.5]))[0]
    assert abs(F - 23370) < 50  # campo usado por Louro (2013) em Serra Negra/Salitre


def test_igrf_lattice_matches_direct():
    lat = np.random.default_rng(1).uniform(-19.2, -19.0, 200)
    lon = np.random.default_rng(2).uniform(-47.0, -46.8, 200)
    h = np.full(200, 1.0)
    t = np.full(200, 2006.0)
    a = im.igrf_lattice_F(lat, lon, h, t)
    b = im.igrf_F(lat, lon, h, t)
    assert np.max(np.abs(a - b)) < 0.1


def test_prism_closed_form_vs_dipoles():
    P = im.test_prism()
    for x, y in [(0, 0), (1500, 0), (0, -1800), (-2500, 2500)]:
        a, b = im.prism_T(x, y, 0.0, P), im.prism_dipoles(x, y, 0.0, P)
        assert abs(a - b) < 0.01 * 80


def test_fft_operators_against_forward_model():
    P = im.test_prism()
    off = (np.arange(161) - 80) * 100.0
    OE, ON = np.meshgrid(off, -off)
    T0 = im.prism_T(ON, OE, 0.0, P)
    L = im.mag_products(T0, 100.0, 200.0)
    Tup = im.prism_T(ON, OE, -200.0, P)
    Tz = (im.prism_T(ON, OE, 5.0, P) - im.prism_T(ON, OE, -5.0, P)) / 10
    s = np.s_[20:-20, 20:-20]
    assert np.sqrt(((L["up"] - Tup)[s] ** 2).sum() / (Tup[s] ** 2).sum()) < 0.02
    assert np.sqrt(((L["dz"] - Tz)[s] ** 2).sum() / (Tz[s] ** 2).sum()) < 0.05


def test_derivatives_on_upward_continued_field():
    # d_up = 100: ∂T/∂z deve ser a derivada do campo do modelo direto 100 m acima
    P = im.test_prism()
    off = (np.arange(161) - 80) * 100.0
    OE, ON = np.meshgrid(off, -off)
    T0 = im.prism_T(ON, OE, 0.0, P)
    L = im.mag_products(T0, 100.0, 0.0, d_up=100.0)
    Tz = (im.prism_T(ON, OE, -95.0, P) - im.prism_T(ON, OE, -105.0, P)) / 10
    s = np.s_[20:-20, 20:-20]
    assert np.sqrt(((L["dz"] - Tz)[s] ** 2).sum() / (Tz[s] ** 2).sum()) < 0.05


def test_pipeline_asa_over_body(tmp_path):
    R = im.selftest(verbose=False, tmpdir=str(tmp_path))
    bad = [r for r in R if not r[1]]
    assert not bad, bad


def test_cli_process_writes_outputs(tmp_path):
    f = im.synth_xyz(str(tmp_path / "p.xyz"), half=4000, ds=40)
    im.main(["process", f, "--cell", "100", "--out", str(tmp_path / "o")])
    out = os.listdir(tmp_path / "o")
    assert "asa.asc" in out and "lineage.json" in out


# ---------------------------------------------------------------- nivelamento, micronivelamento, sutura, NSS, Euler


def _pts(path):
    sn = im.sniff(path)
    pts, _, _ = im.read_points(path, sn)
    E, N = im.ll2utm(pts["_lat"], pts["_lon"])
    return pts, E, N


def test_tie_levelling_removes_line_offsets(tmp_path):
    f = im.synth_xyz(str(tmp_path / "dc.xyz"), half=7000, ds=25, line_dc=20.0)
    pts, E, N = _pts(f)
    _, info = im.detect_lines(E, N, pts["_block"], pts["_blocks"])
    assert sum(q["kind"] == "tie" for q in info["lines"]) == 3 and abs(info["spacing"] - 400) < 1 and min(info["az"], 180 - info["az"]) < 0.1
    _, st, _ = im.tie_level(E, N, pts["magigrf"], info["lines"])
    assert st["n_int"] == 108 and st["reduction_pct"] > 90 and st["rms_after"] < 0.5


def test_tie_levelling_linear_and_heading_detection(tmp_path):
    f = im.synth_xyz(str(tmp_path / "dr.xyz"), half=7000, ds=25, line_dc=20.0, line_slope=3.0)
    pts, E, N = _pts(f)
    _, info = im.detect_lines(E, N)  # sem blocos: separa pelas mudanças de rumo
    assert sum(q["kind"] == "line" for q in info["lines"]) == 36 and sum(q["kind"] == "tie" for q in info["lines"]) == 3
    _, dc, _ = im.tie_level(E, N, pts["magigrf"], info["lines"], linear=False)
    _, li, _ = im.tie_level(E, N, pts["magigrf"], info["lines"], linear=True)
    assert li["reduction_pct"] > 90 and li["rms_after"] < dc["rms_after"]


def test_nss_centered_for_remanent_magnetization():
    B = im.TEST_BODY
    P = dict(im.test_prism(B), **im.REMANENT)
    off = (np.arange(161) - 80) * 100.0
    OE, ON = np.meshgrid(off, -off)
    T = im.prism_T(ON, OE, 0.0, P)
    L = im.mag_products(T, 100.0, 0.0, B["I"], B["D"])
    dn = math.hypot(*im.asa_centroid(L["nss"], OE, ON))
    da = math.hypot(*im.asa_centroid(L["asa"], OE, ON))
    assert dn < 50 and dn < 0.25 * da
    # o tensor é harmônico: traço nulo
    G = im.gradient_tensor(T, 100.0, B["I"], B["D"])
    assert np.max(np.abs(G["xx"] + G["yy"] + G["zz"])) < 1e-9 * np.max(np.abs(G["zz"])) + 1e-12


def test_euler_prism_top_depth(tmp_path):
    B = im.TEST_BODY
    f = im.synth_xyz(str(tmp_path / "e.xyz"), half=7000, ds=25)
    G, L, meta = im.process(f, cell=100, max_gap=600, up=0, euler_si=1.0, log=lambda s: None)
    S = G["euler"]
    near = S[np.hypot(S[:, 0] - B["E"], S[:, 1] - B["N"]) < 1500]
    assert len(near) >= 5 and abs(np.median(near[:, 2]) - B["top"]) <= 0.2 * B["top"]


def test_stitch_two_surveys_epoch_and_offset(tmp_path):
    B = im.TEST_BODY
    fa = im.synth_xyz(str(tmp_path / "a.xyz"), ext=(-7000, 1400, -6000, 6000), ds=25)
    fb = im.synth_xyz(str(tmp_path / "b.xyz"), ext=(-1400, 7000, -6000, 6000), ds=25, ref_epoch=2011.0, dc=37.0, seed=8)
    GA, _, _ = im.process(fa, cell=100, max_gap=600, up=0, log=lambda s: None)
    GB, _, _ = im.process(fb, cell=100, max_gap=600, up=0, mode="file", log=lambda s: None)
    G, out, U, st = im.stitch(GA, GA["full"], GB, GB["full"], plane=True)
    assert abs(st["mean_diff_before"]) > 50 and st["rms_after"] < 0.5
    # gradiente E–W da diferença IGRF(2006) − IGRF(2011) na área (~0,087 nT/km)
    E = np.array([B["E"] - 7000, B["E"] + 7000])
    la, lo = im.utm2ll(E, np.full(2, B["N"]))
    d = im.igrf_F(la, lo, np.ones(2), np.full(2, 2011.0)) - im.igrf_F(la, lo, np.ones(2), np.full(2, 2006.0))
    assert abs(st["coef"][1] - (d[1] - d[0]) / 14) < 0.03
    gx = G["x0"] + np.arange(G["nx"]) * G["cell"] - B["E"]
    gy = G["y0"] - np.arange(G["ny"]) * G["cell"] - B["N"]
    GX, GY = np.meshgrid(gx, gy)
    e = (out - im.prism_T(GY, GX, 0.0, im.test_prism(B)))[G["mask"]]
    assert abs(e.mean()) < 0.1 and np.sqrt(np.mean(e**2)) < 2.0
    u = U[G["mask"]]
    assert np.isfinite(u).all() and (u >= 0).all()


def test_cli_stitch_and_level(tmp_path):
    fa = im.synth_xyz(str(tmp_path / "a.xyz"), ext=(-5000, 1400, -4000, 4000), ds=40)
    fb = im.synth_xyz(str(tmp_path / "b.xyz"), ext=(-1400, 5000, -4000, 4000), ds=40, dc=25.0, ref_epoch=2006.0)
    im.main(["stitch", fa, fb, "--mode-b", "file", "--out", str(tmp_path / "s")])
    assert "sutura_incerteza.asc" in os.listdir(tmp_path / "s")
    fl = im.synth_xyz(str(tmp_path / "l.xyz"), half=5000, ds=40, line_dc=10.0)
    im.main(["process", fl, "--level", "dc", "--micro", "--euler-si", "1", "--out", str(tmp_path / "o")])
    out = os.listdir(tmp_path / "o")
    assert "nss.asc" in out and "euler.csv" in out
