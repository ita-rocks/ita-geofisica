# Protocol addendum v1.2: test batch after E2-T1 (fixed before any run in this batch)

Written 2026-12-13 before any run below. The SHA-256 of this file and of the two scripts is logged in `batch.sha256` before execution. All runs in this batch are listed here and all are reported, whatever the outcome. Labels, features, model, metrics and the locked T1 baseline (SHA-256 `eec4bb1a…`) are those of E2-T1.

Runs so far, including earlier ones: E2 (fail), E2-T1 (pass), exploratory local-only control, exploratory SIGMINE-effort control. This batch adds 7 runs.

| # | Run | Setting | Type | Criterion |
|---|---|---|---|---|
| 1 | GEO-NS | Train on the northern half of the AOI, test on the southern half, and vice versa (5 km buffer) | Confirmatory | Same three E2-T1 criteria |
| 2 | GEO-EW | The same with the western and eastern halves | Confirmatory | Same three E2-T1 criteria |
| 3 | ABL-MAG | E2-T1 without the magnetic layers (log ASA, log NSS, tilt, AM) | Explanatory | Report the change in AUPRC and S(50%) |
| 4 | ABL-GAMMA | E2-T1 without eTh, K, eU | Explanatory | Report the change in AUPRC and S(50%) |
| 5 | ABL-DEM | E2-T1 without the DEM | Explanatory | Report the change in AUPRC and S(50%) |
| 6 | SEED-1 | E2-T1 with different random fold assignment and model seeds (seed offset 1) | Stability | Report the spread |
| 7 | SEED-2 | The same, seed offset 2 | Stability | Report the spread |
| 8 | PROSPECTIVE | Train on all T1 bodies and complexes, score the whole AOI, and list the 20 strongest local maxima at least 2 km from any known body and 2 km from each other | Prospective | Publish only the SHA-256 of the list now; reveal it after independent confirmation of any new body |

Not in this batch: the full E7 (historical pre-discovery effort), another geological province, and field verification.
