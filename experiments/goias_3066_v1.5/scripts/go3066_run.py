"""Addendum v1.5 — second-province benchmark of E2-T1 on GeoSGB 3066 (Faixa Brasilia Sul). See ADDENDUM_v1.5.md.
Modes:  prereg  -> labels, T1-fraco, evaluation domains, locked baselines (no training) -> go3066_prereg.json
        A       -> GO-INFILL: 25 km block 5-fold CV inside 3066 (identical protocol to E2-T1)
        B       -> TRANSFER 3069 -> 3066: train on all 3069 T1 bodies + complexes, score 3066, evaluate on 3066 T1-fraco
                   outside the 3069 training domain (+5 km)
Usage: python -I go3066_run.py <mode> <work3066> <grd3069> <repo> <geojson> <out dir>"""
import json, os, sys, time, hashlib
import numpy as np
from scipy.ndimage import uniform_filter, maximum_filter, minimum_filter, binary_dilation
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.metrics import average_precision_score
from pyproj import Transformer

MODE, W, GRD, REPO, GJ, OUT = sys.argv[1:7]
sys.path.insert(0, REPO)
from ita import baseline as B
t0 = time.time(); log = lambda *a: print(f'[{time.time()-t0:6.0f}s]', *a, flush=True)
V = json.load(open(os.path.join(W, 'decode_validation.json'))); g = V['grid']
ny, nx, X0, YT, CELL = g['ny'], g['nx'], g['x0'], g['ytop'], g['cell']
T_ll = Transformer.from_crs('EPSG:4326', g['crs'], always_xy=True); T_inv = Transformer.from_crs(g['crs'], 'EPSG:4326', always_xy=True)
Xc = X0 + np.arange(nx) * CELL; Yc = YT - np.arange(ny) * CELL
XX, YY = np.meshgrid(Xc, Yc)


def disk(lon, lat, r_km):
    cx, cy = T_ll.transform(lon, lat)
    i0, i1 = max(0, int((YT - cy - r_km * 1e3) / CELL) - 1), min(ny, int((YT - cy + r_km * 1e3) / CELL) + 2)
    j0, j1 = max(0, int((cx - X0 - r_km * 1e3) / CELL) - 1), min(nx, int((cx - X0 + r_km * 1e3) / CELL) + 2)
    m = np.zeros((ny, nx), bool)
    if i0 < i1 and j0 < j1:
        m[i0:i1, j0:j1] = (XX[i0:i1, j0:j1] - cx) ** 2 + (YY[i0:i1, j0:j1] - cy) ** 2 <= (r_km * 1e3) ** 2
    return m


def pct(a, mask):
    f = np.isfinite(a) & mask; s = np.sort(a[f]); p = np.full(a.shape, np.nan, np.float32)
    lo = np.searchsorted(s, a[f], 'left'); hi = np.searchsorted(s, a[f], 'right'); p[f] = ((lo + hi) / 2) / len(s)
    return p


# ---------------- 3066 layers (decoded ranks) and validity
Ld = lambda f: np.load(os.path.join(W, f))
raw66 = {'asa': Ld('SIGN_pct.npy'), 'nss': Ld('ita_nss.npy'), 'tilt': Ld('ita_tiltasa.npy'), 'mag': Ld('MAG_pct.npy'),
         'th': Ld('TH_PPM_pct.npy'), 'k': Ld('K_PERC_pct.npy'), 'u': Ld('U_PPM_pct.npy'), 'dtm': Ld('DTM_pct.npy')}
valid = Ld('valid.npy').copy()
for v in raw66.values():
    valid &= np.isfinite(v)
raw66 = {k: pct(v, valid) for k, v in raw66.items()}          # every feature = percentile over the 3066 valid footprint

# ---------------- labels
feat = json.load(open(GJ))['features']; pts = []
for f in feat:
    p = f['properties']
    if p.get('lat') is None:
        continue
    cx, cy = T_ll.transform(p['long'], p['lat']); i, j = int(round((YT - cy) / CELL)), int(round((cx - X0) / CELL))
    if 0 <= i < ny and 0 <= j < nx and valid[i, j]:
        pts.append((p.get('corpo'), p['long'], p['lat'], i, j))
mag = np.where(valid, raw66['mag'], 0.5)
p2p = maximum_filter(mag, size=11) - minimum_filter(mag, size=11)           # ~500 m half-window, rank units
P2P_MED = float(np.median([p2p[i, j] for _, _, _, i, j in pts]))
body = np.zeros((ny, nx), bool); weak = np.zeros_like(body); bodies = []
for nm, lon, lat, i, j in pts:
    d = disk(lon, lat, 0.15) & valid; w = bool(p2p[i, j] < P2P_MED)
    body |= d
    if w:
        weak |= d
    bodies.append(dict(corpo=nm, lon=lon, lat=lat, i=i, j=j, p2p_rank=float(p2p[i, j]), weak=w))
C = {c[0]: c for c in B.CPX}; cpx = np.zeros_like(body); cpx_in = []
for c in B.CPX:
    d = disk(c[3], c[2], c[4]) & valid
    if d.any():
        cpx |= d; cpx_in.append(c[0])
weak &= ~cpx
log('3066 T1 bodies in footprint', len(bodies), '| T1-fraco', sum(b['weak'] for b in bodies), 'cells', int(weak.sum()),
    '| p2p median', round(P2P_MED, 4), '| complexes', cpx_in)

# ---------------- 3069 training domain projected on the 3066 grid (for run B exclusion)
CR = (slice(0, 2650), slice(0, 2480))
L9 = lambda f, crop=True: np.load(os.path.join(GRD, f))[CR] if crop else np.load(os.path.join(GRD, f))
gt9 = L9('GT.npy'); asa9 = L9('ita_asa.npy', False)
G9 = B.Grid(*gt9.shape, 183200.0, 8009100.0, 100.0); aoi9 = G9.aoi(gt9, asa9)
raw9 = {'asa': np.log10(np.clip(asa9, 1e-5, None)), 'nss': np.log10(np.clip(L9('ita_nss.npy', False), 1e-5, None)),
        'tilt': L9('ita_tiltasa.npy', False), 'mag': L9('AM.npy'), 'th': L9('eTh.npy'), 'k': L9('Kperc.npy'), 'eu': L9('eU.npy'), 'dtm': L9('MDT.npy')}
valid9 = aoi9.copy()
for v in raw9.values():
    valid9 &= np.isfinite(v)
lon66, lat66 = T_inv.transform(XX, YY); cx9, cy9 = B.T_ll2src.transform(lon66, lat66)
i9 = np.round((8009100.0 - cy9) / 100.0).astype(int); j9 = np.round((cx9 - 183200.0) / 100.0).astype(int)
ok = (i9 >= 0) & (i9 < G9.ny) & (j9 >= 0) & (j9 < G9.nx)
in9 = np.zeros_like(body); in9[ok] = valid9[i9[ok], j9[ok]]
excl9 = binary_dilation(in9, iterations=50)                                  # 3069 training domain + 5 km
del lon66, lat66, cx9, cy9, i9, j9, ok

# ---------------- blocks / folds (identical construction to E2-T1)
bs = 250
bi, bj = np.indices((ny, nx)); blk = (bi // bs) * 1000 + (bj // bs); del bi, bj
ub = np.unique(blk[valid]); rng0 = np.random.default_rng(2026)
fold_of = {b: int(f) for b, f in zip(ub, rng0.permutation(np.arange(ub.size)) % 5)}
for gname, ids in B.GROUPS.items():
    gm = np.zeros_like(body)
    for k in ids:
        if k in cpx_in:
            gm |= disk(C[k][3], C[k][2], C[k][4])
    bl_ = np.unique(blk[gm & valid])
    for b in bl_:
        fold_of[b] = fold_of[bl_[0]]
fold = np.full((ny, nx), -1, np.int8)
for b, f in fold_of.items():
    fold[blk == b] = f

# ---------------- evaluation domains and locked baselines
DOM = {'A': valid, 'B': valid & ~excl9}
nb_excl = sum(1 for b in bodies if excl9[b['i'], b['j']])
for b in bodies:
    b['in_3069_domain_plus5km'] = bool(excl9[b['i'], b['j']])


def make_eval(dom):
    idx = np.flatnonzero(dom.ravel()); y = weak.ravel()[idx]; bflat = blk.ravel()[idx]
    bw = [b for b in np.unique(bflat) if y[bflat == b].any()]

    def evaluate(s):
        ap = float(average_precision_score(y, s))
        sm = np.full((ny, nx), -1e30, np.float32); sm.ravel()[idx] = s
        S = B.area_to_capture(sm, weak & dom, dom)
        per = {}
        for b in bw:
            m = bflat == b
            if y[m].sum() and (~y[m]).sum():
                per[int(b)] = float(average_precision_score(y[m], s[m]))
        return dict(AUPRC=ap, S50=S, per_block=per)
    return idx, y, bw, evaluate


def baseline(run):
    idx, y, bw, ev = make_eval(DOM[run])
    cand = {'SIGN': raw66['asa'], 'MAG': raw66['mag'], '-MAG': 1 - raw66['mag'], 'TH': raw66['th'], '-TH': 1 - raw66['th'],
            'K': raw66['k'], '-K': 1 - raw66['k'], 'U': raw66['u'], '-U': 1 - raw66['u']}
    base = {k: ev(v.ravel()[idx]) for k, v in cand.items()}
    best = max(base, key=lambda k: base[k]['AUPRC'])
    n_w = len({b['corpo'] for b in bodies if b['weak'] and DOM[run][b['i'], b['j']]})
    return dict(run=run, domain_cells=int(idx.size), n_T1_fraco_eval=n_w, weak_cells=int(y.sum()), prevalence=float(y.mean()),
                baseline=base, baseline_best=best, n_blocks_with_weak=len(bw)), (idx, y, bw, ev)


PRE = os.path.join(OUT, 'go3066_prereg.json')
if MODE == 'prereg':
    pre = dict(addendum='v1.5', grid=g, footprint=V['footprint'], n_T1=len(bodies), n_T1_fraco=int(sum(b['weak'] for b in bodies)),
               p2p_rank_median=P2P_MED, complexes_in_footprint=cpx_in, n_bodies_in_3069_domain_plus5km=nb_excl,
               excluded_cells_B=int((valid & excl9).sum()), A=baseline('A')[0], B=baseline('B')[0])
    s = json.dumps(pre, indent=1, sort_keys=True); open(PRE, 'w').write(s)
    json.dump(bodies, open(os.path.join(OUT, 'go3066_bodies.json'), 'w'), indent=0)
    log('BASELINES LOCKED', {r: (pre[r]['baseline_best'], round(pre[r]['baseline'][pre[r]['baseline_best']]['AUPRC'], 5),
                                 round(pre[r]['baseline'][pre[r]['baseline_best']]['S50'], 4), round(pre[r]['prevalence'], 6),
                                 pre[r]['n_T1_fraco_eval']) for r in 'AB'}, 'sha256', hashlib.sha256(s.encode()).hexdigest())
    sys.exit(0)

pre = json.load(open(PRE)); bl, (idx, y_weak, bw, evaluate) = baseline(MODE)
assert abs(bl['baseline'][bl['baseline_best']]['AUPRC'] - pre[MODE]['baseline'][pre[MODE]['baseline_best']]['AUPRC']) < 1e-12
assert bl['baseline_best'] == pre[MODE]['baseline_best']
prev = pre[MODE]['prevalence']; best = pre[MODE]['baseline_best']; bb = bl['baseline'][best]   # recomputed == locked (asserted)


def build(raw, mask, ix):
    fs = []
    for nm, v in raw.items():
        f = np.where(mask, v, np.nanmedian(v[mask])).astype(np.float32); fs.append(f.ravel()[ix])
        for w in (5, 21, 81):
            fs.append(uniform_filter(f, size=w, mode='nearest').astype(np.float32).ravel()[ix])
    return np.stack(fs, axis=1)


def fit_predict(Xtr, pos, unl_pool, Xpred, pred_idx, rng, exclude=None, n_bags=5, n_unl=20000):
    if exclude is not None:
        unl_pool = unl_pool[~exclude]
    out = np.zeros(pred_idx.size, np.float32); nm = 0
    for b in range(n_bags):
        neg = rng.choice(unl_pool, size=min(n_unl, unl_pool.size), replace=False)
        X = np.vstack([Xtr[pos], Xtr[neg]]); y = np.r_[np.ones(pos.size), np.zeros(neg.size)]
        w = np.r_[np.full(pos.size, neg.size / pos.size), np.ones(neg.size)]
        gbm = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, l2_regularization=1.0,
                                             random_state=int(rng.integers(1e9))).fit(X, y, sample_weight=w)
        rf = RandomForestClassifier(n_estimators=150, min_samples_leaf=5, max_features='sqrt', n_jobs=2,
                                    class_weight='balanced', random_state=int(rng.integers(1e9))).fit(X, y)
        for mdl in (gbm, rf):
            for s0 in range(0, pred_idx.size, 1_000_000):
                out[s0:s0 + 1_000_000] += mdl.predict_proba(Xpred[pred_idx[s0:s0 + 1_000_000]])[:, 1]
            nm += 1
    return out / nm


if MODE == 'A':
    X = build(raw66, valid, idx); log('X', X.shape)
    pos_all = (body | cpx).ravel()[idx]; oof = np.full(idx.size, np.nan, np.float32)
    for k in range(5):
        test_m = fold == k; buf = binary_dilation(test_m, iterations=50)
        te = np.flatnonzero(test_m.ravel()[idx]); train_ok = ~buf.ravel()[idx]
        pos = np.flatnonzero(pos_all & train_ok); unl = np.flatnonzero(~pos_all & train_ok); rng = np.random.default_rng(100 + k)
        log(f'fold {k}: train pos cells {pos.size}, test cells {te.size}')
        s1 = fit_predict(X, pos, unl, X, unl, rng); thr = np.quantile(s1, 1 - 0.075)
        oof[te] = fit_predict(X, pos, unl, X, te, rng, exclude=s1 >= thr)
        log(f'fold {k} done')
    score = oof
else:  # B
    # 3069 training set exactly as E2-T1 (labels: all T1 bodies in the 3069 AOI, r = 150 m, + complexes G1-G4)
    raw9p = {k: pct(v, valid9) for k, v in raw9.items()}
    idx9 = np.flatnonzero(valid9.ravel()); body9 = np.zeros_like(valid9)
    n9 = 0
    for f in feat:
        p = f['properties']
        if p.get('lat') is None:
            continue
        i, j, _, _ = G9.ll2ij(p['long'], p['lat']); i, j = int(round(i)), int(round(j))
        if 0 <= i < G9.ny and 0 <= j < G9.nx and valid9[i, j]:
            body9 |= G9.disk(p['long'], p['lat'], 0.15) & valid9; n9 += 1
    cpx9 = np.zeros_like(valid9)
    for c in B.CPX:
        cpx9 |= G9.disk(c[3], c[2], c[4])
    pos9 = np.flatnonzero((body9 | cpx9).ravel()[idx9]); unl9 = np.flatnonzero(~(body9 | cpx9).ravel()[idx9])
    log('3069 train: bodies', n9, 'pos cells', pos9.size, 'unl cells', unl9.size)
    X9 = build(raw9p, valid9, idx9); X66 = build(raw66, valid, idx); log('X9', X9.shape, 'X66', X66.shape)
    rng = np.random.default_rng(100)
    s1 = fit_predict(X9, pos9, unl9, X9, unl9, rng); thr = np.quantile(s1, 1 - 0.075)
    score = fit_predict(X9, pos9, unl9, X66, np.arange(idx.size), rng, exclude=s1 >= thr)

model = evaluate(score)
wins = [b for b in model['per_block'] if b in bb['per_block'] and model['per_block'][b] > bb['per_block'][b]]
nb = len([b for b in model['per_block'] if b in bb['per_block']])
c1 = model['AUPRC'] >= 1.5 * bb['AUPRC'] and model['AUPRC'] >= 2 * prev
c2 = model['S50'] <= 0.5 * bb['S50']
c3 = nb > 0 and len(wins) >= np.ceil(2 / 3 * nb)
res = dict(run={'A': 'GO-INFILL', 'B': 'TRANSFER-3069-to-3066'}[MODE], prereg_sha256=hashlib.sha256(open(PRE, 'rb').read()).hexdigest(),
           prevalence=prev, n_T1_fraco_eval=pre[MODE]['n_T1_fraco_eval'], baseline_best=best, baseline=bb, model=model,
           crit_auprc=bool(c1), crit_area=bool(c2), crit_blocks=bool(c3), blocks_won=len(wins), blocks_total=nb,
           verdict='PASS' if (c1 and c2 and c3) else 'FAIL', ratio_auprc=model['AUPRC'] / bb['AUPRC'], ratio_area=model['S50'] / bb['S50'])
np.save(os.path.join(OUT, f'go3066_{MODE}_score.npy'), score)
json.dump(res, open(os.path.join(OUT, f'go3066_{MODE}_results.json'), 'w'), indent=1)
log('MODEL AUPRC', round(model['AUPRC'], 5), 'vs', best, round(bb['AUPRC'], 5), '| S50', round(model['S50'], 4), 'vs', round(bb['S50'], 4),
    '| blocks', len(wins), '/', nb, '| VERDICT', res['verdict'])
