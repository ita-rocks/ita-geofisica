"""Pre-registered baselines B (ASA) and B' (NSS) of protocol v1.1.3 (sections 3.3.6 and 4.4). No model training.

Metrics
-------
S_k(q)   area-to-capture: smallest fraction of the AOI, taken in decreasing score order, that contains the fraction q
         of the group-k polygon (primary metric, q = 50 %).
S_k*(q)  perfect ranking: q * polygon area / AOI area.
A_k(x%)  fraction of the polygon inside the top x % of the AOI (ties split proportionally).
p_k      polygon-shift null: the group's polygons are rigidly translated and rotated to random positions inside the AOI
         (without overlapping other groups) and S_k(50 %) is recomputed on the same score map; p = fraction of positions
         with S <= observed (protocol definition; with n draws, p = 0 means p < 1/n).
Saturation rule: group k is saturated for the baseline if S_k^B(50 %) <= 2 * S_k*(50 %).

Polygons are discs with the inventory radius (LITO polygons not yet digitised).
"""
import numpy as np
from pyproj import Transformer

CRS_GRID = 'EPSG:22523'     # Córrego Alegre / UTM 23S (GeoSGB 3069 grids)
T_ll2src = Transformer.from_crs('EPSG:4326', CRS_GRID, always_xy=True)
T_src2ll = Transformer.from_crs(CRS_GRID, 'EPSG:4326', always_xy=True)

# id, name, lat, lon, radius_km (equivalent radius of the inventory area where available), group
CPX = [('cat1', 'Catalão I', -18.133, -47.80, 3.0, 1), ('cat2', 'Catalão II', -18.05, -47.866, 2.0, 1),
       ('sn', 'Serra Negra', -18.93, -46.85, 4.55, 2), ('sal1', 'Salitre I', -19.07, -46.79, 2.6, 2),
       ('sal2', 'Salitre II', -18.995, -46.757, 1.3, 2), ('sal3', 'Salitre III', -19.15, -46.70, 1.0, 2),
       ('arx', 'Araxá', -19.66, -46.94, 2.25, 3), ('tap', 'Tapira', -19.88, -46.83, 3.34, 4)]
PRAT = ('prat', 'Pratinha I', -19.75, -46.1667)          # blind target (sanity check E5)
GROUPS = {'G2': ['sn', 'sal1', 'sal2', 'sal3'], 'G3': ['arx'], 'G4': ['tap'], 'G1': ['cat1', 'cat2']}
AOI_BBOX = dict(lat_max=-17.8, lat_min=-20.3, lon_min=-48.2, lon_max=-46.0)


class Grid:
    """Node grid in EPSG:22523, row 0 = north. x0 = easting of column 0, ytop = northing of row 0."""

    def __init__(self, ny, nx, x0, ytop, cell):
        self.ny, self.nx, self.x0, self.ytop, self.cell = ny, nx, x0, ytop, cell
        self.x = x0 + np.arange(nx) * cell
        self.y = ytop - np.arange(ny) * cell
        self.X, self.Y = np.meshgrid(self.x, self.y)

    def ll2ij(self, lon, lat):
        cx, cy = T_ll2src.transform(lon, lat)
        return (self.ytop - cy) / self.cell, (cx - self.x0) / self.cell, cx, cy

    def disk(self, lon, lat, r_km):
        cx, cy = T_ll2src.transform(lon, lat)
        return ((self.X - cx) ** 2 + (self.Y - cy) ** 2) <= (r_km * 1000) ** 2

    def aoi(self, *finite_maps):
        LON, LAT = T_src2ll.transform(self.X, self.Y)
        m = (LAT <= AOI_BBOX['lat_max']) & (LAT >= AOI_BBOX['lat_min']) & (LON >= AOI_BBOX['lon_min']) & (LON <= AOI_BBOX['lon_max'])
        for a in finite_maps:
            m &= np.isfinite(a)
        return m


def area_to_capture(score, poly, aoi, q=0.5):
    """S(q), conservative tie handling: threshold = upper q-quantile of the polygon scores; ties enter whole."""
    s = np.sort(score[aoi]); p = score[poly & aoi]
    ps = np.sort(p)[::-1]; m = ps[int(np.ceil(q * ps.size)) - 1]
    return float(1 - np.searchsorted(s, m, 'left') / s.size)


def S_and_A(score, poly, aoi, cellkm2):
    s = score[aoi]; p = score[poly & aoi]
    if p.size == 0:
        return None
    srt = np.sort(s)

    def frac_ge(v): return 1 - np.searchsorted(srt, v, 'left') / s.size

    def frac_gt(v): return 1 - np.searchsorted(srt, v, 'right') / s.size
    ps = np.sort(p)[::-1]; m = ps[int(np.ceil(.5 * ps.size)) - 1]
    S_cons = frac_ge(m)
    # random tie-break (expected value): AOI ordered by score plus an infinitesimal jitter; mean of 3 draws
    rng = np.random.default_rng(0); Ss = []
    pmask = (poly & aoi)[aoi]
    for _ in range(3):
        sc = s + rng.random(s.size) * 1e-9
        order = np.argsort(-sc); cum = np.cumsum(pmask[order])
        k = np.searchsorted(cum, np.ceil(.5 * pmask.sum())); Ss.append((k + 1) / s.size)
    S_exp = float(np.mean(Ss))
    A = {}
    for xq in (.0025, .005, .02):
        thr = np.quantile(s, 1 - xq)
        above = frac_gt(thr); tie = frac_ge(thr) - above
        share = (xq - above) / tie if tie > 0 else 0
        A[str(xq * 100) + '%'] = float(((p > thr).sum() + share * (p == thr).sum()) / p.size)
    S_star = .5 * p.size / s.size
    return dict(S_cons=float(S_cons), S_exp=S_exp, S_star=float(S_star), sat=bool(S_cons <= 2 * S_star), sat_exp=bool(S_exp <= 2 * S_star), A=A,
                n_poly=int(p.size), poly_km2=float(p.size * cellkm2), poly_cover=float(p.size / max(1, poly.sum())))


def null_shift(score, G, aoi, discs, others, n=1000, seed=1, max_tries_factor=200):
    """Polygon-shift null. discs: list of (lon, lat, r_km) of the group. Returns the array of null S(50 %)."""
    rng = np.random.default_rng(seed); s = np.sort(score[aoi]); out = []
    cen = [T_ll2src.transform(lon, lat) + (r,) for lon, lat, r in discs]
    gx = np.mean([c[0] for c in cen]); gy = np.mean([c[1] for c in cen])
    xs, ys, X, Y, nx, ny = G.x, G.y, G.X, G.Y, G.nx, G.ny
    tries = 0
    while len(out) < n and tries < n * max_tries_factor:
        tries += 1; th = rng.random() * 2 * np.pi; tx = rng.uniform(xs[0], xs[-1]); ty = rng.uniform(ys[-1], ys[0])
        vals = []; ok = True
        for cx, cy, r in cen:
            dx, dy = cx - gx, cy - gy; px = tx + dx * np.cos(th) - dy * np.sin(th); py = ty + dx * np.sin(th) + dy * np.cos(th)
            j0, j1 = np.searchsorted(xs, px - r * 1000), np.searchsorted(xs, px + r * 1000)
            i0, i1 = np.searchsorted(-ys, -(py + r * 1000)), np.searchsorted(-ys, -(py - r * 1000))
            if j0 <= 0 or i0 <= 0 or j1 >= nx or i1 >= ny:
                ok = False; break
            sub = ((X[i0:i1, j0:j1] - px) ** 2 + (Y[i0:i1, j0:j1] - py) ** 2) <= (r * 1000) ** 2
            if not aoi[i0:i1, j0:j1][sub].all() or others[i0:i1, j0:j1][sub].any():
                ok = False; break
            vals.append(score[i0:i1, j0:j1][sub])
        if not ok:
            continue
        p = np.sort(np.concatenate(vals))[::-1]; m = p[int(np.ceil(.5 * p.size)) - 1]
        out.append(1 - np.searchsorted(s, m, 'left') / s.size)
    return np.array(out)


def percentile_of(sorted_aoi, v):
    """Fraction of the AOI strictly below v (0 = lowest, 1 = highest)."""
    return float(np.searchsorted(sorted_aoi, v, 'left') / sorted_aoi.size)


def run(scores, G, aoi, n_null=500, log=print):
    """Full baseline table for a dict of score maps (same shape as G). Reproduces results/baseline_B.json."""
    cellkm2 = (G.cell / 1000) ** 2; NA = int(aoi.sum())
    res = {'aoi_cells': NA, 'aoi_km2': NA * cellkm2, 'cell_m': G.cell, 'groups': {}, 'complexes': {}, 'pratinha': {}}
    C = {c[0]: c for c in CPX}
    allpoly = {g: np.zeros_like(aoi) for g in GROUPS}
    for g, ids in GROUPS.items():
        for i in ids:
            allpoly[g] |= G.disk(C[i][3], C[i][2], C[i][4])
    for g, ids in GROUPS.items():
        poly = allpoly[g]; res['groups'][g] = {'ids': ids, 'in_footprint_frac': float((poly & aoi).sum() / poly.sum())}
        if (poly & aoi).sum() == 0:
            res['groups'][g]['note'] = 'outside the 3069 footprint (Catalão lies in the Faixa Brasília Sul survey, 3066)'
            continue
        others = np.zeros_like(aoi)
        for h in GROUPS:
            if h != g:
                others |= allpoly[h]
        for sn, sc in scores.items():
            r = S_and_A(sc, poly, aoi, cellkm2)
            ns = null_shift(sc, G, aoi, [(C[i][3], C[i][2], C[i][4]) for i in ids], others, n=n_null)
            r['p_null'] = float((ns <= r['S_cons']).mean()) if ns.size else None; r['n_null'] = int(ns.size)
            res['groups'][g][sn] = r
            log(g, sn, {k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items() if k != 'A'})
    for c in CPX:
        poly = G.disk(c[3], c[2], c[4]) & aoi; i, j, _, _ = G.ll2ij(c[3], c[2]); i, j = int(round(i)), int(round(j))
        d = {'name': c[1], 'inside': bool(0 <= i < G.ny and 0 <= j < G.nx and aoi[i, j])}
        if d['inside']:
            for sn, sc in scores.items():
                s = np.sort(sc[aoi])
                d[sn] = {'centro_pct': percentile_of(s, sc[i, j]), 'max_pct': percentile_of(s, np.nanmax(sc[poly])),
                         'mediana_pct': percentile_of(s, np.nanmedian(sc[poly])), 'centro': float(sc[i, j]),
                         'max': float(np.nanmax(sc[poly])), 'mediana': float(np.nanmedian(sc[poly]))}
        res['complexes'][c[0]] = d
    i, j, _, _ = G.ll2ij(PRAT[3], PRAT[2]); i, j = int(round(i)), int(round(j))
    for sn, sc in scores.items():
        s = np.sort(sc[aoi]); res['pratinha'][sn] = percentile_of(s, sc[i, j])
        dk = G.disk(PRAT[3], PRAT[2], 5) & aoi
        res['pratinha'][sn + '_max5km'] = percentile_of(s, np.nanmax(sc[dk]))     # max within 5 km of the centre
    res['score_quantiles'] = {sn: [float(q) for q in np.percentile(sc[aoi], [50, 90, 99, 99.5, 99.75])] for sn, sc in scores.items()}
    return res


def euler_near(E, G=None):
    """Euler solutions (array n x 7: E, N, depth, sigma_z, B, i, j) within inventory radius + 1 km of each complex,
    and within 9 km of Pratinha I."""
    out = {}
    pts = [(c[1], c[3], c[2], c[4] + 1.0) for c in CPX] + [(PRAT[1], PRAT[3], PRAT[2], 9.0)]
    for nm, lon, lat, R in pts:
        cx, cy = T_ll2src.transform(lon, lat); m = np.hypot(E[:, 0] - cx, E[:, 1] - cy) <= R * 1000
        if m.sum() == 0:
            continue
        z = E[m, 2]; out[nm] = dict(n=int(m.sum()), depth_median_m=float(np.median(z)), depth_q25_q75=[float(np.percentile(z, 25)), float(np.percentile(z, 75))])
    return out
