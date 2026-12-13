"""Step 1: read the GeoSGB 3069 Geosoft grids, verify SHA-256, write float32 .npy (row 0 = north).
Usage: python scripts/01_grids.py <dir with the *-3069.grd files> <work dir>"""
import hashlib, json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from ita.geosoft_grd import read_grd

RAW, WORK = sys.argv[1], sys.argv[2]
os.makedirs(WORK, exist_ok=True)
man = json.load(open(os.path.join(os.path.dirname(__file__), '..', 'results', 'data_manifest.json')))
for name, ref in man['files'].items():
    f = os.path.join(RAW, name)
    h = hashlib.sha256(open(f, 'rb').read()).hexdigest()
    flag = 'OK' if h == ref['sha256'] else 'MISMATCH (expected %s)' % ref['sha256']
    g = read_grd(f)
    assert (g['nx'], g['ny'], g['dx'], g['x0'], g['y0']) == (3713, 3607, 100.0, 183200.0, 7648500.0), name
    np.save(os.path.join(WORK, name.split('-')[0] + '.npy'), g['z'])
    print(name, 'sha256', flag, g['z'].shape, flush=True)
