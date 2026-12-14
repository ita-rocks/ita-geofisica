"""Addendum v1.6 — Quadrilátero Ferrífero benchmark of the E2-T1 method (iron, gold, manganese if eligible) on the
Codemig Área 2 aerogeophysics. See ADDENDUM_v1.6.md. Method, CV, seeds and pass rule copied from e2t1/e2t1_run.py.
Modes:  prereg      -> labels for FE / AU / MN, folds, locked single-layer baselines (no training) -> qf_prereg.json
        FE | AU | MN -> one PU-bagging run, 25 km block 5-fold CV, 5 km buffer, out-of-fold scores -> qf_<RUN>_*.{json,npy}
Usage: python -I qf_run.py <mode> <work dir> <repo dir> <geojson> <out dir>"""
import json, os, sys, time, hashlib
import numpy as np
from scipy.ndimage import uniform_filter, binary_dilation
from scipy.spatial import cKDTree
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.metrics import average_precision_score
from pyproj import Transformer

MODE, W, REPO, GJ, OUT = sys.argv[1:6]
sys.path.insert(0, REPO)
from ita import baseline as B
t0 = time.time(); log = lambda *a: print(f'[{time.time()-t0:6.0f}s]', *a, flush=True)
g = json.load(open(os.path.join(W, 'grid.json'))); NY, NX, X0, YT, CELL = g['ny'], g['nx'], g['x0'], g['ytop'], g['cell']
T_ll = Transformer.from_crs('EPSG:4326', 'EPSG:22523', always_xy=True)
Ld = lambda f: np.load(os.path.join(W, f))
valid = Ld('valid.npy')
LAYERS = {'SIGN': Ld('SIGN.npy'), 'MAG': Ld('MAG.npy'), 'TH': Ld('TH.npy'), 'K': Ld('K.npy'), 'U': Ld('U.npy'), 'MDT': Ld('MDT.npy')}
idx = np.flatnonzero(valid.ravel())
RULES = {'FE': ('ferro', 'hematita', 'itabirito'), 'AU': ('ouro',), 'MN': ('manganês', 'manganes')}
MIN_MN = 60

# ---------------- labels: substance match, inside valid, greedy 200 m dedupe in OBJECTID order, disk r = 150 m
feat = json.load(open(GJ))['features']


def labels(run):
    pts = []
    for f in feat:
        p = f['properties']; subs = [s.strip().lower() for s in str(p.get('SUBSTANCIAS') or '').split(',')]
        if not any(any(k in s for k in RULES[run]) for s in subs):
            continue
        lon, lat = f['geometry']['coordinates'][:2]; cx, cy = T_ll.transform(lon, lat)
        i, j = int(round((YT - cy) / CELL)), int(round((cx - X0) / CELL))
        if 0 <= i < NY and 0 <= j < NX and valid[i, j]:
            pts.append(dict(OBJECTID=p.get('OBJECTID'), lon=lon, lat=lat, x=cx, y=cy, i=i, j=j, status=p.get('STATUS_ECONOMICO'),
                            importancia=p.get('IMPORTANCIA'), subs=p.get('SUBSTANCIAS')))
    n_in = len(pts); pts.sort(key=lambda d: d['OBJECTID']); keep = []
    for d in pts:
        if keep:
            tr = cKDTree([(k['x'], k['y']) for k in keep])
            if tr.query_ball_point((d['x'], d['y']), 200.0):
                continue
        keep.append(d)
    body = np.zeros((NY, NX), bool)
    for d in keep:
        i0, i1, j0, j1 = max(0, d['i'] - 3), min(NY, d['i'] + 4), max(0, d['j'] - 3), min(NX, d['j'] + 4)
        yy = YT - np.arange(i0, i1) * CELL; xx = X0 + np.arange(j0, j1) * CELL
        body[i0:i1, j0:j1] |= ((xx[None, :] - d['x']) ** 2 + (yy[:, None] - d['y']) ** 2) <= 150.0 ** 2
    body &= valid
    return n_in, keep, body


# ---------------- blocks / folds (E2-T1: 25 km blocks from the grid origin, seed 2026, 5 folds)
bs = 250
bi, bj = np.indices((NY, NX)); blk = (bi // bs) * 1000 + (bj // bs)
ub = np.unique(blk[valid]); rng0 = np.random.default_rng(2026)
fold_of = {b: int(f) for b, f in zip(ub, rng0.permutation(np.arange(ub.size)) % 5)}
fold = np.zeros((NY, NX), np.int8) - 1
for b, f in fold_of.items():
    fold[blk == b] = f
bflat = blk.ravel()[idx]


def make_eval(body):
    y = body.ravel()[idx]; blocks_pos = [int(b) for b in ub if (body & (blk == b)).any()]

    def evaluate(score_flat, pts):
        ap = float(average_precision_score(y, score_flat))
        sm = np.full((NY, NX), -1e30, np.float64); sm.ravel()[idx] = score_flat
        S = B.area_to_capture(sm, body, valid)
        per = {}
        for b in blocks_pos:
            m = bflat == b
            if y[m].sum() and (~y[m]).sum():
                per[b] = float(average_precision_score(y[m], score_flat[m]))
        srt = np.sort(score_flat); top = {}
        for x in (0.01, 0.05, 0.10):    # occurrence captured if the area with score >= its cell's score is <= x
            fr = np.array([1 - np.searchsorted(srt, sm[d['i'], d['j']], 'left') / srt.size for d in pts])
            top[f'{int(x*100)}%'] = int((fr <= x).sum())
        return dict(AUPRC=ap, S50=S, per_block=per, top_capture=top, n_points=len(pts))
    return y, blocks_pos, evaluate


PREREG = os.path.join(OUT, 'qf_prereg.json')
if MODE == 'prereg':
    pre = dict(addendum='v1.6', grid=g, n_blocks=int(ub.size), runs={})
    for run in ('FE', 'AU', 'MN'):
        n_in, pts, body = labels(run)
        y, blocks_pos, evaluate = make_eval(body)
        r = dict(n_points_in_valid=n_in, n_points_dedup=len(pts), n_pos_cells=int(body.sum()), prevalence=float(y.mean()),
                 n_blocks_with_pos=len(blocks_pos), status=dict(zip(*np.unique([str(d['status']) for d in pts], return_counts=True))))
        r['status'] = {k: int(v) for k, v in r['status'].items()}
        if run == 'MN' and len(pts) < MIN_MN:
            r['eligible'] = False; pre['runs'][run] = r; log(run, 'NOT eligible', len(pts)); continue
        r['eligible'] = True
        base = {}
        for nm, v in LAYERS.items():
            s = v.ravel()[idx].astype(np.float64)
            for sg, lab in ((1, '+'), (-1, '-')):
                base[nm + lab] = evaluate(sg * s, pts)
        best = max(base, key=lambda k: base[k]['AUPRC'])
        r['baseline_all'] = {k: dict(AUPRC=v['AUPRC'], S50=v['S50']) for k, v in base.items()}
        r['baseline_best'] = best; r['baseline'] = base[best]
        json.dump(pts, open(os.path.join(OUT, f'qf_{run}_points.json'), 'w'))
        pre['runs'][run] = r
        log(run, 'in', n_in, 'dedup', len(pts), 'cells', int(body.sum()), 'prev', round(r['prevalence'], 6), 'blocks+', len(blocks_pos),
            '| baseline', best, round(base[best]['AUPRC'], 5), round(base[best]['S50'], 4), base[best]['top_capture'])
    s = json.dumps(pre, indent=1, sort_keys=True, default=float); open(PREREG, 'w').write(s)
    log('BASELINES LOCKED sha256', hashlib.sha256(s.encode()).hexdigest())
    sys.exit(0)

# ---------------- one run
RUN = MODE; pre = json.load(open(PREREG)); pr = pre['runs'][RUN]
assert pr['eligible'], RUN + ' not eligible'
n_in, pts, body = labels(RUN)
assert len(pts) == pr['n_points_dedup'] and int(body.sum()) == pr['n_pos_cells']
y, blocks_pos, evaluate = make_eval(body); prev = float(y.mean()); best = pr['baseline_best']; bb = pr['baseline']
log(RUN, 'points', len(pts), 'cells', int(body.sum()), 'baseline (locked)', best, round(bb['AUPRC'], 5), round(bb['S50'], 4))
raw = {'log_asa': np.log10(np.clip(LAYERS['SIGN'], 1e-5, None)), 'log_nss': np.log10(np.clip(Ld('ita_nss.npy'), 1e-5, None)),
       'tilt_asa': Ld('ita_tiltasa.npy'), 'am': LAYERS['MAG'], 'eth': LAYERS['TH'], 'k': LAYERS['K'], 'eu': LAYERS['U'], 'mdt': LAYERS['MDT']}
feats, names = [], []
for nm, v in raw.items():
    f = np.where(np.isfinite(v), v, np.nanmedian(v[valid])).astype(np.float32); feats.append(f.ravel()[idx]); names.append(nm)
    for w in (5, 21, 81):
        feats.append(uniform_filter(f, size=w, mode='nearest').astype(np.float32).ravel()[idx]); names.append(f'{nm}_m{w}')
Xall = np.stack(feats, axis=1); del feats, raw
log('X', Xall.shape, names)
pos_all = y; fold_flat = fold.ravel()[idx]


def fit_predict(pos, unl_pool, pred_idx, rng, exclude=None, n_bags=5, n_unl=20000):
    if exclude is not None:
        unl_pool = unl_pool[~exclude]
    out = np.zeros(pred_idx.size, np.float32); nm = 0
    for b in range(n_bags):
        neg = rng.choice(unl_pool, size=min(n_unl, unl_pool.size), replace=False)
        X = np.vstack([Xall[pos], Xall[neg]]); yy = np.r_[np.ones(pos.size), np.zeros(neg.size)]
        w = np.r_[np.full(pos.size, neg.size / pos.size), np.ones(neg.size)]
        gbm = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, l2_regularization=1.0,
                                             random_state=int(rng.integers(1e9))).fit(X, yy, sample_weight=w)
        rf = RandomForestClassifier(n_estimators=150, min_samples_leaf=5, max_features='sqrt', n_jobs=2,
                                    class_weight='balanced', random_state=int(rng.integers(1e9))).fit(X, yy)
        for mdl in (gbm, rf):
            for s0 in range(0, pred_idx.size, 1_000_000):
                out[s0:s0 + 1_000_000] += mdl.predict_proba(Xall[pred_idx[s0:s0 + 1_000_000]])[:, 1]
            nm += 1
    return out / nm


oof = np.full(idx.size, np.nan, np.float32); fold_info = []
for k in range(5):
    test_m = fold == k
    buf = binary_dilation(test_m, iterations=50)                             # 5 km exclusion zone (as E2-T1)
    test_flat = test_m.ravel()[idx]; train_ok = ~buf.ravel()[idx]
    pos = np.flatnonzero(pos_all & train_ok); unl = np.flatnonzero(~pos_all & train_ok)
    te = np.flatnonzero(test_flat); rng = np.random.default_rng(100 + k)
    log(f'fold {k}: train pos cells {pos.size}, test cells {te.size}, test pos cells {int(pos_all[te].sum())}')
    fold_info.append(dict(fold=k, train_pos=int(pos.size), test_cells=int(te.size), test_pos=int(pos_all[te].sum())))
    if pos.size == 0:
        raise SystemExit('no training positives in fold %d' % k)
    s1 = fit_predict(pos, unl, unl, rng)                                     # pass 1 scores on unlabeled (train side)
    thr = np.quantile(s1, 1 - 0.075)
    oof[te] = fit_predict(pos, unl, te, rng, exclude=s1 >= thr)
    log(f'fold {k} done')
assert np.isfinite(oof).all()
model = evaluate(oof, pts)
bpb = {int(k): v for k, v in bb['per_block'].items()}
wins = [b for b in model['per_block'] if b in bpb and model['per_block'][b] > bpb[b]]
nb = len([b for b in model['per_block'] if b in bpb])
c1 = model['AUPRC'] >= 1.5 * bb['AUPRC'] and model['AUPRC'] >= 2 * prev
c2 = model['S50'] <= 0.5 * bb['S50']
c3 = nb > 0 and len(wins) >= np.ceil(2 / 3 * nb)
res = dict(run=RUN, addendum='v1.6', features=names, prevalence=prev, model=model, baseline_best=best, baseline=bb, folds=fold_info,
           crit_auprc=bool(c1), crit_area=bool(c2), crit_blocks=bool(c3), blocks_won=len(wins), blocks_total=nb,
           verdict='PASS' if (c1 and c2 and c3) else 'FAIL', ratio_auprc=model['AUPRC'] / bb['AUPRC'], ratio_area=model['S50'] / bb['S50'],
           auprc_over_prev=model['AUPRC'] / prev, runtime_s=time.time() - t0)
np.save(os.path.join(OUT, f'qf_{RUN}_oof.npy'), oof)
json.dump(res, open(os.path.join(OUT, f'qf_{RUN}_results.json'), 'w'), indent=1)
log(RUN, 'MODEL AUPRC', round(model['AUPRC'], 5), 'vs', round(bb['AUPRC'], 5), '| S50', round(model['S50'], 4), 'vs', round(bb['S50'], 4),
    '| blocks', len(wins), '/', nb, '| top', model['top_capture'], 'vs', bb['top_capture'], '| VERDICT', res['verdict'])
