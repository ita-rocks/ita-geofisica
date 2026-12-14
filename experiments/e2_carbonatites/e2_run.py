"""E2 (protocol v1.1.3, §4.4): PU-bagging model (GBM + RF) vs the pre-registered baseline, task T2, LOGO by group.
Run once, as specified. Pass rule: in all non-saturated groups except at most one, S_model(50%) <= 0.5 * S_baseline(50%),
where the baseline is the better of B (ASA) and B' (NSS) in each group (published with the protocol hash).
Usage: python e2_run.py <grd dir> <repo dir> <out dir>"""
import json, os, sys, time
import numpy as np
from scipy.ndimage import uniform_filter
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier

GRD, REPO, OUT = sys.argv[1:4]
sys.path.insert(0, REPO)
from ita import baseline as B
t0 = time.time(); log = lambda *a: print(f'[{time.time()-t0:6.0f}s]', *a, flush=True)
CR = (slice(0, 2650), slice(0, 2480))
L = lambda f, crop=True: np.load(os.path.join(GRD, f))[CR] if crop else np.load(os.path.join(GRD, f))

gt = L('GT.npy'); asa = L('ita_asa.npy', False); nss = L('ita_nss.npy', False); tilt = L('ita_tiltasa.npy', False)
G = B.Grid(*gt.shape, 183200.0, 8009100.0, 100.0)
aoi = G.aoi(gt, asa)
base = {'B_ASA': asa, 'Bp_NSS': nss}
raw = {'log_asa': np.log10(np.clip(asa, 1e-5, None)), 'log_nss': np.log10(np.clip(nss, 1e-5, None)), 'tilt_asa': tilt,
       'am': L('AM.npy'), 'eth': L('eTh.npy'), 'k': L('Kperc.npy'), 'eu': L('eU.npy'), 'mdt': L('MDT.npy')}
valid = aoi.copy()
for v in raw.values():
    valid &= np.isfinite(v)
log('AOI cells', int(aoi.sum()), 'valid', int(valid.sum()))

# multiscale features: value + window means at 0.5, 2, 8 km (5, 21, 81 cells), NaN filled with AOI median before filtering
feats, names = [], []
for nm, v in raw.items():
    f = np.where(np.isfinite(v), v, np.nanmedian(v[aoi])).astype(np.float32)
    feats.append(f); names.append(nm)
    for w, lab in ((5, '0.5km'), (21, '2km'), (81, '8km')):
        feats.append(uniform_filter(f, size=w, mode='nearest').astype(np.float32)); names.append(f'{nm}_mean{lab}')
log('features', len(names))
idx = np.flatnonzero(valid.ravel())
Xall = np.stack([f.ravel()[idx] for f in feats], axis=1); del feats
log('X', Xall.shape)

C = {c[0]: c for c in B.CPX}
poly = {g: np.zeros_like(aoi) for g in B.GROUPS}
for g, ids in B.GROUPS.items():
    for i in ids:
        poly[g] |= G.disk(C[i][3], C[i][2], C[i][4])


def buffer_mask(g, km):
    m = np.zeros_like(aoi)
    for i in B.GROUPS[g]:
        m |= G.disk(C[i][3], C[i][2], C[i][4] + km)
    return m


def fit_predict(pos, unl_pool, rng, n_bags=5, n_unl=20000, exclude=None):
    """PU-bagging: each bag = all positives + random unlabeled as pseudo-negatives. Returns mean score over AOI cells."""
    if exclude is not None:
        unl_pool = unl_pool[~exclude]
    score = np.zeros(Xall.shape[0], np.float32); nm = 0
    for b in range(n_bags):
        neg = rng.choice(unl_pool, size=min(n_unl, unl_pool.size), replace=False)
        X = np.vstack([Xall[pos], Xall[neg]]); y = np.r_[np.ones(pos.size), np.zeros(neg.size)]
        w = np.r_[np.full(pos.size, neg.size / pos.size), np.ones(neg.size)]
        gbm = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, l2_regularization=1.0,
                                             random_state=int(rng.integers(1e9))).fit(X, y, sample_weight=w)
        rf = RandomForestClassifier(n_estimators=150, min_samples_leaf=5, max_features='sqrt', n_jobs=2,
                                    class_weight='balanced', random_state=int(rng.integers(1e9))).fit(X, y)
        for mdl in (gbm, rf):
            for s0 in range(0, Xall.shape[0], 1_000_000):
                score[s0:s0 + 1_000_000] += mdl.predict_proba(Xall[s0:s0 + 1_000_000])[:, 1]
            nm += 1
        log('   bag', b + 1, 'done')
    return score / nm


res = {'protocol': 'v1.1.3 SHA-256 a773fd3c…dc534', 'features': names, 'groups': {}, 'model': 'PU-bagging, 5 bags x (HistGBM + RF), 2-pass (spy exclusion 7.5%)'}
pos_cells = {g: np.flatnonzero((poly[g] & valid).ravel()[idx]) for g in B.GROUPS}
bl = json.load(open(os.path.join(GRD, 'baseline_B.json')))
for g in ['G2', 'G3', 'G4']:
    log('=== test group', g)
    train_groups = [h for h in ['G2', 'G3', 'G4'] if h != g]          # G1 (Catalão) outside the 3069 footprint
    pos = np.concatenate([pos_cells[h] for h in train_groups])
    excl = buffer_mask(g, 15).ravel()[idx]                              # test group + 15 km buffer never enters training
    allpos = np.zeros(idx.size, bool)
    for h in B.GROUPS:
        allpos |= (poly[h] & valid).ravel()[idx]
    unl_pool = np.flatnonzero(~excl & ~allpos)
    rng = np.random.default_rng(42)
    s1 = fit_predict(pos, unl_pool, rng)                                  # pass 1
    thr = np.quantile(s1[unl_pool], 1 - 0.075)                          # pass 2: drop the 7.5 % unlabeled most like positives
    s2 = fit_predict(pos, unl_pool, rng, exclude=s1[unl_pool] >= thr)
    score = np.full(aoi.shape, np.nan, np.float32); score.ravel()[idx] = s2
    score_aoi = np.where(valid, score, np.nanmin(s2) - 1)               # invalid AOI cells rank last
    others = np.zeros_like(aoi)
    for h in B.GROUPS:
        if h != g:
            others |= poly[h]
    r = B.S_and_A(score_aoi, poly[g], aoi, 0.01)
    ns = B.null_shift(score_aoi, G, aoi, [(C[i][3], C[i][2], C[i][4]) for i in B.GROUPS[g]], others, n=500)
    r['p_null'] = float((ns <= r['S_cons']).mean()); r['p_null_conservative'] = float(((ns <= r['S_cons']).sum() + 1) / (ns.size + 1))
    b_asa, b_nss = bl['groups'][g]['B_Ita_ASA']['S_cons'], bl['groups'][g]['Bp_Ita_NSS']['S_cons']
    b_best = min(b_asa, b_nss); sat = bl['groups'][g]['B_Ita_ASA']['sat'] and bl['groups'][g]['Bp_Ita_NSS']['sat']
    r.update(baseline_best=b_best, baseline_ASA=b_asa, baseline_NSS=b_nss, baseline_saturated=sat,
             ratio_model_over_baseline=r['S_cons'] / b_best, halved=bool(r['S_cons'] <= 0.5 * b_best), train_groups=train_groups)
    res['groups'][g] = r
    np.save(os.path.join(OUT, f'score_{g}.npy'), score)
    log(g, 'S_model', round(r['S_cons'], 5), 'baseline', round(b_best, 5), 'ratio', round(r['S_cons'] / b_best, 3), 'p', r['p_null'])
    json.dump(res, open(os.path.join(OUT, 'e2_results.json'), 'w'), indent=1)

ns_groups = [g for g in res['groups'] if not res['groups'][g]['baseline_saturated']]
n_half = sum(res['groups'][g]['halved'] for g in ns_groups)
res['verdict'] = ('not informative (ceiling)' if len(ns_groups) < 2 else
                  'PASS' if n_half >= len(ns_groups) - 1 else 'FAIL (baseline ties or wins: ML does not add in T2)')
res['n_groups_halved'] = n_half; res['n_groups_nonsaturated'] = len(ns_groups)
json.dump(res, open(os.path.join(OUT, 'e2_results.json'), 'w'), indent=1)
log('VERDICT', res['verdict'], n_half, '/', len(ns_groups))
