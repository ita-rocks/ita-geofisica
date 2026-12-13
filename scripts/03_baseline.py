"""Step 3: pre-registered baselines B (ASA) and B' (NSS), protocol v1.1.3 §3.3.6 / §4.4, on GeoSGB 3069.
Usage: python scripts/03_baseline.py <work dir>  -> <work dir>/baseline_B.json"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from ita import baseline as B
WORK = sys.argv[1]; W = lambda f: os.path.join(WORK, f)
CR = (slice(0, 2650), slice(0, 2480))
gt = np.load(W('GT.npy'))[CR]; asa = np.load(W('ita_asa.npy')); nss = np.load(W('ita_nss.npy')); asa0 = np.load(W('ita_asa_up0.npy'))
G = B.Grid(*gt.shape, 183200.0, 8009100.0, 100.0)
aoi = G.aoi(gt, asa)
print('AOI ∩ 3069:', int(aoi.sum()), 'cells', round(aoi.sum() * 0.01), 'km²', flush=True)
scores = {'B_Ita_ASA': asa, 'B_SGB_GT': gt, 'B_Ita_ASA_up0': asa0, 'Bp_Ita_NSS': nss}
res = B.run(scores, G, aoi, n_null=500)
print('Pratinha I', res['pratinha'])
json.dump(res, open(W('baseline_B.json'), 'w'), indent=1, ensure_ascii=False)
