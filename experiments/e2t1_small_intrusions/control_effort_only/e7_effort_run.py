"""EXPLORATORY E7-proxy (not pre-registered): exploration-effort-only model. Same labels, folds, model and metrics as E2-T1,
but features = SIGMINE (ANM, current processes, MG) effort proxies only: inside a diamond title, diamond-title and
all-title coverage in 0.5/2/8 km windows, distance to nearest diamond title. Titles may postdate discoveries, so this is an
upper bound of how much exploration footprint alone explains.
E2-T1 (protocol v1.1.3, §4.4): PU-bagging model vs single-attribute baseline on T1-fraco (small intrusions, < 100 nT).
Fixed before running (written here, file hashed before execution):
- Labels T1: Projeto Diamante Brasil layer 0 (SGB geoportal), all bodies inside the 3069 AOI; each body = disk r = 150 m.
  Carbonatite complexes (G1-G4) are also T1 positives (protocol §4.2) but never enter the T1-fraco evaluation.
- T1-fraco: body whose AM peak-to-peak within 500 m of the point is < 100 nT (raw grid, no model).
- CV: 25 km blocks, 5 folds by block (seeded), complex groups never split; 5 km exclusion buffer around test blocks.
- Model: same as E2 (32 multiscale features; PU-bagging 5 bags x HistGBM + RF; 2 passes with 7.5 % spy exclusion).
- Baseline: better of ASA and NSS (by pooled AUPRC on T1-fraco), computed and hashed BEFORE any training.
- Pass rule (§4.4): AUPRC_model >= 1.5 x AUPRC_base and >= 2 x prevalence, AND S_model(50 %) <= 0.5 x S_base(50 %),
  AND model AUPRC > baseline AUPRC in >= 2/3 of the blocks that contain T1-fraco bodies.
Usage: python e2t1_run.py <grd dir> <repo dir> <geojson> <out dir>"""
import json, os, sys, time, hashlib
import numpy as np
from scipy.ndimage import uniform_filter, maximum_filter, minimum_filter
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.metrics import average_precision_score

GRD, REPO, GJ, OUT = sys.argv[1:5]
sys.path.insert(0, REPO)
from ita import baseline as B
t0 = time.time(); log = lambda *a: print(f'[{time.time()-t0:6.0f}s]', *a, flush=True)
CR = (slice(0, 2650), slice(0, 2480))
L = lambda f, crop=True: np.load(os.path.join(GRD, f))[CR] if crop else np.load(os.path.join(GRD, f))
gt = L('GT.npy'); asa = L('ita_asa.npy', False); nss = L('ita_nss.npy', False); tilt = L('ita_tiltasa.npy', False); am = L('AM.npy')
G = B.Grid(*gt.shape, 183200.0, 8009100.0, 100.0)
aoi = G.aoi(gt, asa)
raw = {'log_asa': np.log10(np.clip(asa, 1e-5, None)), 'log_nss': np.log10(np.clip(nss, 1e-5, None)), 'tilt_asa': tilt,
       'am': am, 'eth': L('eTh.npy'), 'k': L('Kperc.npy'), 'eu': L('eU.npy'), 'mdt': L('MDT.npy')}
valid = aoi.copy()
for v in raw.values():
    valid &= np.isfinite(v)

# ---- labels
feat = json.load(open(GJ))['features']
pts = []
for f in feat:
    p = f['properties']
    if p.get('lat') is None:
        continue
    i, j, cx, cy = G.ll2ij(p['long'], p['lat']); i, j = int(round(i)), int(round(j))
    if 0 <= i < G.ny and 0 <= j < G.nx and valid[i, j]:
        pts.append((p.get('corpo'), p['long'], p['lat'], i, j, cx, cy))
log('T1 bodies inside AOI:', len(pts))
amf = np.where(np.isfinite(am), am, np.nanmedian(am[aoi]))
p2p = maximum_filter(amf, size=11) - minimum_filter(amf, size=11)          # ~500 m half-window
body = np.zeros_like(aoi); weak = np.zeros_like(aoi); bodies = []
for nm, lon, lat, i, j, cx, cy in pts:
    d = G.disk(lon, lat, 0.15) & valid
    w = bool(p2p[i, j] < 100)
    body |= d
    if w:
        weak |= d
    bodies.append(dict(corpo=nm, lon=lon, lat=lat, i=i, j=j, p2p_nT=float(p2p[i, j]), weak=w))
C = {c[0]: c for c in B.CPX}
cpx = np.zeros_like(aoi)
for c in B.CPX:
    cpx |= G.disk(c[3], c[2], c[4])
weak &= ~cpx
log('T1-fraco bodies:', sum(b['weak'] for b in bodies), 'cells', int(weak.sum()))

# ---- blocks / folds
bs = 250                                                                     # 25 km
bi, bj = np.indices(aoi.shape); blk = (bi // bs) * 1000 + (bj // bs)
ub = np.unique(blk[valid]); rng0 = np.random.default_rng(2026)
fold_of = {b: int(f) for b, f in zip(ub, rng0.permutation(np.arange(ub.size)) % 5)}
for g, ids in B.GROUPS.items():                                               # keep each complex group in one fold
    gm = np.zeros_like(aoi)
    for k in ids:
        gm |= G.disk(C[k][3], C[k][2], C[k][4])
    bl_ = np.unique(blk[gm & valid])
    for b in bl_:
        fold_of[b] = fold_of[bl_[0]]
fold = np.vectorize(fold_of.get, otypes=[int])(blk) if False else np.zeros(aoi.shape, np.int8) - 1
for b, f in fold_of.items():
    fold[blk == b] = f

# ---- baseline, hashed before training
idx = np.flatnonzero(valid.ravel())
y_weak = weak.ravel()[idx]; prev = float(y_weak.mean())
base_scores = {'ASA': asa.ravel()[idx], 'NSS': nss.ravel()[idx]}
blocks_with_weak = [b for b in ub if (weak & (blk == b)).any()]


def evaluate(score_flat):
    ap = float(average_precision_score(y_weak, score_flat))
    sm = np.full(aoi.shape, -np.inf, np.float32); sm.ravel()[idx] = score_flat
    S = B.area_to_capture(np.where(valid, sm, -1e30), weak, aoi)
    per = {}
    bflat = blk.ravel()[idx]
    for b in blocks_with_weak:
        m = bflat == b
        if y_weak[m].sum() and (~y_weak[m]).sum():
            per[int(b)] = float(average_precision_score(y_weak[m], score_flat[m]))
    return dict(AUPRC=ap, S50=S, per_block=per)


base = {k: evaluate(v) for k, v in base_scores.items()}
best = max(base, key=lambda k: base[k]['AUPRC'])
prereg = dict(protocol='v1.1.3', n_T1=len(bodies), n_T1_fraco=int(sum(b['weak'] for b in bodies)), prevalence=prev,
              baseline=base, baseline_best=best, n_blocks_with_weak=len(blocks_with_weak))
s = json.dumps(prereg, indent=1, sort_keys=True); open(os.path.join(OUT, 'e2t1_baseline_prereg.json'), 'w').write(s)
log('BASELINE LOCKED', best, {k: (round(v['AUPRC'], 5), round(v['S50'], 5)) for k, v in base.items()},
    'prevalence', round(prev, 6), 'sha256', hashlib.sha256(s.encode()).hexdigest())
json.dump(bodies, open(os.path.join(OUT, 'e2t1_bodies.json'), 'w'))

# ---- effort features (SIGMINE)
import shapefile
from PIL import Image, ImageDraw
from scipy.ndimage import distance_transform_edt
from pyproj import Transformer
T = Transformer.from_crs('EPSG:4674', 'EPSG:22523', always_xy=True)
dia = Image.new('L', (G.nx, G.ny), 0); allt = Image.new('L', (G.nx, G.ny), 0); dd, da = ImageDraw.Draw(dia), ImageDraw.Draw(allt)
rd = shapefile.Reader(os.environ['SIGMINE']); fl = [f[0] for f in rd.fields[1:]]; isub = fl.index('SUBS')
for sr in rd.iterShapeRecords():
    sh = sr.shape
    if not sh.points:
        continue
    isd = 'DIAMA' in str(sr.record[isub]).upper()
    parts = list(sh.parts) + [len(sh.points)]
    for a, b in zip(parts[:-1], parts[1:]):
        lon, lat = zip(*sh.points[a:b]); x, y = T.transform(lon, lat)
        px = [((xx - G.x0) / G.cell, (G.ytop - yy) / G.cell) for xx, yy in zip(x, y)]
        if max(p[0] for p in px) < 0 or min(p[0] for p in px) > G.nx or max(p[1] for p in px) < 0 or min(p[1] for p in px) > G.ny:
            continue
        da.polygon(px, fill=1)
        if isd:
            dd.polygon(px, fill=1)
dia = np.array(dia, np.float32); allt = np.array(allt, np.float32)
log('diamond-title cells', int(dia.sum()), 'all-title cells', int(allt.sum()))
feats = [dia.ravel()[idx], (distance_transform_edt(dia == 0) * 0.1).astype(np.float32).ravel()[idx]]
for f in (dia, allt):
    for w in (5, 21, 81):
        feats.append(uniform_filter(f, size=w, mode='nearest').astype(np.float32).ravel()[idx])
Xall = np.stack(feats, axis=1); del feats
log('X', Xall.shape)
pos_all = (body | cpx).ravel()[idx]
fold_flat = fold.ravel()[idx]
from scipy.ndimage import binary_dilation


def fit_predict(pos, unl_pool, pred_idx, rng, exclude=None, n_bags=5, n_unl=20000):
    if exclude is not None:
        unl_pool = unl_pool[~exclude]
    out = np.zeros(pred_idx.size, np.float32); nm = 0
    for b in range(n_bags):
        neg = rng.choice(unl_pool, size=min(n_unl, unl_pool.size), replace=False)
        X = np.vstack([Xall[pos], Xall[neg]]); y = np.r_[np.ones(pos.size), np.zeros(neg.size)]
        w = np.r_[np.full(pos.size, neg.size / pos.size), np.ones(neg.size)]
        gbm = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, l2_regularization=1.0,
                                             random_state=int(rng.integers(1e9))).fit(X, y, sample_weight=w)
        rf = RandomForestClassifier(n_estimators=150, min_samples_leaf=5, max_features='sqrt', n_jobs=2,
                                    class_weight='balanced', random_state=int(rng.integers(1e9))).fit(X, y)
        for mdl in (gbm, rf):
            for s0 in range(0, pred_idx.size, 1_000_000):
                out[s0:s0 + 1_000_000] += mdl.predict_proba(Xall[pred_idx[s0:s0 + 1_000_000]])[:, 1]
            nm += 1
    return out / nm


oof = np.full(idx.size, np.nan, np.float32)
for k in range(5):
    test_m = fold == k
    buf = binary_dilation(test_m, iterations=50)                             # 5 km exclusion zone
    test_flat = test_m.ravel()[idx]; train_ok = ~buf.ravel()[idx]
    pos = np.flatnonzero(pos_all & train_ok); unl = np.flatnonzero(~pos_all & train_ok)
    te = np.flatnonzero(test_flat); rng = np.random.default_rng(100 + k)
    log(f'fold {k}: train pos cells {pos.size}, test cells {te.size}')
    s1 = fit_predict(pos, unl, unl, rng)                                     # pass 1 scores on unlabeled (train side)
    thr = np.quantile(s1, 1 - 0.075)
    oof[te] = fit_predict(pos, unl, te, rng, exclude=s1 >= thr)
    log(f'fold {k} done')
model = evaluate(oof)
bb = base[best]
wins = [b for b in model['per_block'] if b in bb['per_block'] and model['per_block'][b] > bb['per_block'][b]]
nb = len([b for b in model['per_block'] if b in bb['per_block']])
c1 = model['AUPRC'] >= 1.5 * bb['AUPRC'] and model['AUPRC'] >= 2 * prev
c2 = model['S50'] <= 0.5 * bb['S50']
c3 = nb > 0 and len(wins) >= np.ceil(2 / 3 * nb)
res = dict(prereg_baseline=prereg, model=model, baseline_best=best, crit_auprc=bool(c1), crit_area=bool(c2), crit_blocks=bool(c3),
           blocks_won=len(wins), blocks_total=nb, verdict='PASS' if (c1 and c2 and c3) else 'FAIL',
           ratio_auprc=model['AUPRC'] / bb['AUPRC'], ratio_area=model['S50'] / bb['S50'])
np.save(os.path.join(OUT, 'e2t1_oof.npy'), oof)
json.dump(res, open(os.path.join(OUT, 'e2t1_results.json'), 'w'), indent=1)
log('MODEL AUPRC', round(model['AUPRC'], 5), 'vs', round(bb['AUPRC'], 5), '| S50', round(model['S50'], 5), 'vs', round(bb['S50'], 5),
    '| blocks', len(wins), '/', nb, '| VERDICT', res['verdict'])
