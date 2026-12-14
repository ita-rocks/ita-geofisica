"""Decode GeoSGB 3066 (Faixa Brasilia Sul) colour-rendered GeoTIFFs (Geosoft MapExport, 39-class equalized colour
table, unshaded versions) into ordinal grids on a common 100 m grid in the native projection of sheet 22
(SAD69 / UTM 22S, .ipj).  Approach = data3069/scripts/decode.py adapted: here the unshaded TIFFs carry exactly the
39 legend colours (+ white = outside survey), so each pixel is decoded exactly to its legend class index (0 = bottom
of legend = lowest value), then 2x2-block mean (50 m -> 100 m; >= 50 % valid pixels) and empirical CDF (percentile).
Validation: legend-fit residuals, hue-arc monotonicity, sheet 22 vs sheet 23 (same data, UTM 23S) after reprojection.
Usage: python -I decode3066.py <raw dir (…/3011)> <out dir>"""
import sys, os, json, numpy as np, tifffile
from PIL import Image
RAW, OUT = sys.argv[1:3]
F = 2
LAYERS = ['MAG', 'SIGN', 'TH_PPM', 'K_PERC', 'U_PPM', 'DTM']
# MAG legend boundaries (nT), bottom -> top, transcribed from leg_MAG.jpg (38 boundaries, 39 classes)
MAG_B = [-222, -127, -90, -70, -56, -47, -40, -34, -30, -25, -22, -18, -16, -13, -11, -8, -6, -4, -2, 0, 2, 4, 6, 8, 10, 12,
         14, 16, 19, 21, 24, 27, 30, 33, 37, 43, 52, 76]
PROJ = {'22': '+proj=utm +zone=22 +south +ellps=aust_SA +towgs84=-66.87,4.37,-38.52,0,0,0,0 +units=m +no_defs',
        '23': '+proj=utm +zone=23 +south +ellps=aust_SA +towgs84=-66.87,4.37,-38.52,0,0,0,0 +units=m +no_defs'}


def legend_colours(path):
    a = np.asarray(Image.open(path).convert('RGB')).astype(float)
    col = a[:, 300:370].mean(1); dark = col.sum(1) < 200; segs = []; s = None
    for y in range(len(col)):
        if not dark[y] and s is None: s = y
        if dark[y] and s is not None:
            if y - s > 20: segs.append((s, y))
            s = None
    assert len(segs) == 39, (path, len(segs))
    c = np.array([np.median(a[s0 + 8:s1 - 8, 300:370].reshape(-1, 3), 0) for s0, s1 in segs])
    return c[::-1]                                   # index 0 = bottom box = lowest value


def hue_arc(rgb):
    rgb = np.asarray(rgb, float); mx = rgb.max(-1); mn = rgb.min(-1); d = np.maximum(mx - mn, 1e-6)
    r, g, b = rgb[..., 0], rgb[..., 1], rgb[..., 2]
    h = np.where(mx == r, ((g - b) / d) % 6, np.where(mx == g, (b - r) / d + 2, (r - g) / d + 4)) * 60.0
    arc = (240.0 - h) % 360.0; arc = np.where(arc > 330, arc - 360, arc)
    s = (mx - mn) / np.maximum(mx, 1e-6)
    return arc + (1 - s) * 30 * (arc > 250)        # top pinks: lighter (less saturated) = higher


def read_tile(sheet, n):
    f = tifffile.TiffFile(os.path.join(RAW, sheet, n + '.tif')); p = f.pages[0]
    tg = {k.name: k.value for k in p.tags.values()}
    sc = tg['ModelPixelScaleTag']; tp = tg['ModelTiepointTag']
    a = p.asarray()
    # tiepoint raster (i, j) (pixel-is-area, .5 = centre) -> (X, Y): centre x of column 0, centre y of row 0
    xc0 = tp[3] - (tp[0] - 0.5) * sc[0]; yc0 = tp[4] + (tp[1] - 0.5) * sc[1]
    return a, xc0, yc0, sc[0]


def decode(sheet, n, val, align=None):
    a, xc0, yc0, cell = read_tile(sheet, n)
    leg = legend_colours(os.path.join(RAW, sheet, 'leg_' + n + '.jpg'))
    p = (a[..., 0].astype(np.int32) << 16) | (a[..., 1].astype(np.int32) << 8) | a[..., 2]
    u, inv = np.unique(p, return_inverse=True); inv = inv.reshape(p.shape)
    urgb = np.stack([(u >> 16) & 255, (u >> 8) & 255, u & 255], 1).astype(float)
    cls = np.full(u.size, np.nan, np.float32); res = []
    for k, c in enumerate(urgb):
        if (c == 255).all():
            continue
        d = np.sqrt(((leg - c) ** 2).sum(1)); o = np.argsort(d)
        cls[k] = o[0]; res.append((float(d[o[0]]), float(d[o[1]]), int(o[0])))
    used = sorted(r[2] for r in res)
    from scipy.stats import spearmanr
    arc = hue_arc(leg)
    v = dict(n_colours=len(res), classes_used=len(set(used)), injective=len(set(used)) == len(used),
             max_resid_rgb=max(r[0] for r in res), min_margin_rgb=min(r[1] - r[0] for r in res),
             legend_hue_monotonic_spearman=float(spearmanr(np.arange(39), arc).correlation),
             legend_hue_nondecreasing=bool((np.diff(arc) >= -1e-6).all()),
             tif_palette_hue_vs_class_spearman=float(spearmanr(hue_arc(np.array([urgb[k] for k in range(len(urgb)) if np.isfinite(cls[k])])),
                                                               [cls[k] for k in range(len(urgb)) if np.isfinite(cls[k])]).correlation))
    val[f'{sheet}/{n}'] = v
    c = cls[inv]                                         # class index per 50 m pixel, NaN outside survey
    if align is not None:                                # crop/pad at 50 m so that pixel centres coincide with the reference
        rny, rnx, rx0, ry0 = align
        dj = int(round((rx0 - xc0) / cell)); di = int(round((yc0 - ry0) / cell))
        assert abs((rx0 - xc0) / cell - dj) < 1e-3 and abs((yc0 - ry0) / cell - di) < 1e-3
        cc = np.full((rny, rnx), np.nan, np.float32); sub = c[max(di, 0):, max(dj, 0):][:rny, :rnx]
        cc[:sub.shape[0], :sub.shape[1]] = sub; c = cc; xc0, yc0 = rx0, ry0
    ny, nx = c.shape; ny2, nx2 = ny // F, nx // F
    b = c[:ny2 * F, :nx2 * F].reshape(ny2, F, nx2, F).transpose(0, 2, 1, 3).reshape(ny2, nx2, F * F)
    import warnings; warnings.simplefilter('ignore')
    m = np.nanmean(b, -1); cnt = np.isfinite(b).sum(-1); m[cnt < F * F * 0.5] = np.nan
    x0 = xc0 + (F - 1) / 2 * cell; y0 = yc0 - (F - 1) / 2 * cell
    return m.astype(np.float32), c, x0, y0, cell * F


def to_pct(m, mask=None):
    f = np.isfinite(m) if mask is None else (np.isfinite(m) & mask)
    s = np.sort(m[f]); p = np.full(m.shape, np.nan, np.float32)
    lo = np.searchsorted(s, m[f], 'left'); hi = np.searchsorted(s, m[f], 'right'); p[f] = ((lo + hi) / 2) / len(s)
    return p


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True); val = {}
    ref = None; cls50 = {}; al = None
    for n in LAYERS:
        m, c50, x0, y0, cell = decode('22', n, val, al)
        if ref is None:
            ref = (m.shape, x0, y0); a0, xa, ya, _ = read_tile('22', n); al = (a0.shape[0], a0.shape[1], xa, ya); del a0
        assert m.shape == ref[0] and abs(x0 - ref[1]) < 1e-3 and abs(y0 - ref[2]) < 1e-3
        np.save(os.path.join(OUT, n + '_cls.npy'), m); cls50[n] = c50
        print(n, m.shape, val['22/' + n], flush=True)
    (ny, nx), x0, y0 = ref
    grid = dict(crs=PROJ['22'], ny=ny, nx=nx, x0=x0, ytop=y0, cell=100.0, note='node = centre of the 2x2 block of 50 m pixels')
    # MAG nT proxy (legend class mid-points), on the 50 m pixels, then 2x2 mean
    bnd = np.array(MAG_B, float); mid = np.r_[bnd[0] - (bnd[1] - bnd[0]) / 2, (bnd[:-1] + bnd[1:]) / 2, bnd[-1] + (bnd[-1] - bnd[-2]) / 2]
    c = cls50['MAG']; nt = np.where(np.isfinite(c), mid[np.nan_to_num(c, nan=0).astype(int)], np.nan)
    b = nt[:ny * F, :nx * F].reshape(ny, F, nx, F).transpose(0, 2, 1, 3).reshape(ny, nx, F * F)
    import warnings; warnings.simplefilter('ignore')
    mn = np.nanmean(b, -1); mn[np.isfinite(b).sum(-1) < 2] = np.nan
    np.save(os.path.join(OUT, 'MAG_nTproxy.npy'), mn.astype(np.float32))
    # cross-check: sheet 23 (same survey, UTM 23S) reprojected onto the sheet-22 grid (nearest), Spearman per layer
    from pyproj import Transformer
    from scipy.stats import spearmanr
    T = Transformer.from_crs(PROJ['22'], PROJ['23'], always_xy=True)
    X = x0 + np.arange(nx) * 100.0; Y = y0 - np.arange(ny) * 100.0
    XX, YY = np.meshgrid(X[::5], Y[::5]); x23, y23 = T.transform(XX, YY)
    xc = {}
    for n in ['MAG', 'SIGN', 'TH_PPM']:
        m23, _, ax0, ay0, acell = decode('23', n, val)
        jj = np.round((x23 - ax0) / acell).astype(int); ii = np.round((ay0 - y23) / acell).astype(int)
        ok = (ii >= 0) & (ii < m23.shape[0]) & (jj >= 0) & (jj < m23.shape[1])
        v23 = np.full(XX.shape, np.nan); v23[ok] = m23[ii[ok], jj[ok]]
        v22 = np.load(os.path.join(OUT, n + '_cls.npy'))[::5, ::5]
        f = np.isfinite(v23) & np.isfinite(v22)
        xc[n] = dict(n=int(f.sum()), spearman=float(spearmanr(v22[f], v23[f]).correlation),
                     frac_within_1class=float((np.abs(v22[f] - v23[f]) <= 1).mean()))
        print('sheet22 vs sheet23', n, xc[n], flush=True)
    valid = np.ones((ny, nx), bool)
    for n in LAYERS:
        valid &= np.isfinite(np.load(os.path.join(OUT, n + '_cls.npy')))
    np.save(os.path.join(OUT, 'valid.npy'), valid)
    T2 = Transformer.from_crs(PROJ['22'], 'EPSG:4326', always_xy=True)
    ii, jj = np.nonzero(valid); lon, lat = T2.transform(X[jj], Y[ii])
    fp = dict(lon_min=float(lon.min()), lon_max=float(lon.max()), lat_min=float(lat.min()), lat_max=float(lat.max()),
              valid_cells=int(valid.sum()), valid_km2=float(valid.sum() * 0.01))
    for n in LAYERS:
        np.save(os.path.join(OUT, n + '_pct.npy'), to_pct(np.load(os.path.join(OUT, n + '_cls.npy')), valid))
    json.dump(dict(grid=grid, footprint=fp, legend_fit=val, sheet22_vs_sheet23=xc, mag_legend_boundaries_nT=MAG_B,
                   mag_class_mid_nT=mid.tolist()), open(os.path.join(OUT, 'decode_validation.json'), 'w'), indent=1)
    print(json.dumps(fp))
