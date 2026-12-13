#!/usr/bin/env bash
# End-to-end reproduction of the GeoSGB 3069 benchmark.
# Usage: scripts/reproduce.sh "<folder with the 7 *-3069.grd files>" [work dir]
set -euo pipefail
RAW="$1"; WORK="${2:-work/3069}"; HERE="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$WORK"
python "$HERE/01_grids.py"   "$RAW" "$WORK"     # read grids, verify SHA-256
python "$HERE/02_process.py" "$WORK"            # ASA, tilt, NSS, Euler, validation vs SGB total gradient
python "$HERE/03_baseline.py" "$WORK"           # S(50%), A(x%), polygon-shift null, Pratinha I
python "$HERE/04_figures.py" "$WORK"            # results/figures
for f in validation.json baseline_B.json; do
  python - "$WORK/$f" "$HERE/../results/$f" <<'PY'
import json, sys
a, b = (json.load(open(p)) for p in sys.argv[1:3])
def walk(x, y, p=''):
    if isinstance(x, dict):
        for k in x: yield from walk(x[k], y.get(k) if isinstance(y, dict) else None, p + '/' + k)
    elif isinstance(x, float) and isinstance(y, float):
        if abs(x - y) > 1e-9 * max(1, abs(y)): yield p
    elif x != y and not p.endswith('/note'): yield p
d = list(walk(a, b)); print(sys.argv[1], 'matches results/' if not d else 'DIFFERS at %d keys: %s' % (len(d), d[:5]))
PY
done
