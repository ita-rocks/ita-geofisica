"""Area-to-capture S(q), A(x%) and the polygon-shift null on synthetic score maps."""
import numpy as np

from ita import baseline as B


def setup(ny=300, nx=300):
    G = B.Grid(ny, nx, 300000.0, 7900000.0, 100.0)
    aoi = np.ones((ny, nx), bool)
    poly = ((G.X - G.x[150]) ** 2 + (G.Y - G.y[150]) ** 2) <= 1500.0 ** 2
    return G, aoi, poly


def brute_S(score, poly, aoi, q=0.5):
    o = np.argsort(-score[aoi], kind='stable'); c = np.cumsum(poly[aoi][o])
    return (np.searchsorted(c, np.ceil(q * poly[aoi].sum())) + 1) / aoi.sum()


def test_perfect_ranking_reaches_S_star():
    G, aoi, poly = setup(); rng = np.random.default_rng(0)
    score = rng.random(aoi.shape) + 10 * poly
    r = B.S_and_A(score, poly, aoi, 0.01)
    assert abs(r['S_cons'] - r['S_star']) <= 1.5 / aoi.sum() and r['sat']
    assert r['A']['2.0%'] == 1.0


def test_S_matches_brute_force_and_random_score():
    G, aoi, poly = setup(); rng = np.random.default_rng(1)
    for score in (rng.random(aoi.shape), rng.random(aoi.shape) + 0.3 * poly):
        assert abs(B.area_to_capture(score, poly, aoi) - brute_S(score, poly, aoi)) <= 1.5 / aoi.sum()
    s = B.area_to_capture(rng.random(aoi.shape), poly, aoi)
    assert 0.4 < s < 0.6                                   # random ranking: about half the AOI


def test_null_shift_p_values():
    G, aoi, poly = setup(); rng = np.random.default_rng(2)
    others = np.zeros_like(aoi)
    from scipy import ndimage
    smooth = ndimage.gaussian_filter(rng.normal(size=aoi.shape), 8)
    lon, lat = B.T_src2ll.transform(G.x[150], G.y[150])
    # informative map: polygon on top -> p = 0
    sc = smooth + 5 * poly
    ns = B.null_shift(sc, G, aoi, [(lon, lat, 1.5)], others, n=200)
    assert ns.size == 200 and (ns <= B.area_to_capture(sc, poly, aoi)).mean() == 0
    # uninformative map: observed S is a typical draw from the null
    ns = B.null_shift(smooth, G, aoi, [(lon, lat, 1.5)], others, n=200)
    p = (ns <= B.area_to_capture(smooth, poly, aoi)).mean()
    assert 0.02 < p < 0.98
