# Experiments (protocol v1.1.3, §4.4)

Each experiment script was hashed (SHA-256 + UTC time, `*.sha256`) before it was run, and was run once, as written. Results are reported whatever they are, as the protocol requires.

## E2 — model vs baseline on the large carbonatite complexes (task T2) · FAIL

[`e2_carbonatites/`](e2_carbonatites/)

The model is a PU-bagging ensemble (HistGBM + RF, 5 bags, 2 passes). It uses 32 multiscale features: ASA, NSS, tilt, AM, eTh, K, eU and DEM, each at the cell and as 0.5 / 2 / 8 km means. Evaluation is leave-one-group-out, with a 15 km buffer around the held-out group.

The metric is S(50%): the fraction of the AOI needed to capture half of the held-out group's polygon. The baseline is the better of ASA and NSS in each group, published with the protocol hash.

| Group | Model S(50%) | Baseline S(50%) | Ratio | Null p |
|---|---|---|---|---|
| G2 Serra Negra + Salitre I–III | 1.565 % | 0.466 % | 3.36 | 0.006 |
| G3 Araxá | 2.902 % | 1.302 % | 2.23 | 0.020 |
| G4 Tapira | 0.429 % | 0.458 % | 0.94 | < 0.002 |

The pass rule required halving S(50%) in all groups but at most one. No group was halved, so E2 fails: **the model does not add value over the single magnetic attribute for the large, strongly magnetic complexes.**

The protocol anticipated this. With two training complexes per fold, the model cannot learn more than the magnetic anomaly already shows.

## E2-T1 — model vs baseline on small, weakly magnetic intrusions (decisive test) · PASS

[`e2t1_small_intrusions/`](e2t1_small_intrusions/)

**Labels.** SGB Projeto Diamante Brasil, layer 0 (kimberlitic/kamafugitic bodies), gives 624 bodies inside the AOI. **T1-fraco** is the subset with AM peak-to-peak < 100 nT within 500 m, defined from the raw grid with no model: 417 bodies.

**Validation.** Spatial CV uses 25 km blocks in 5 folds, with a 5 km exclusion zone around the test blocks. The model and features are the same as in E2.

**Baseline.** The better of ASA and NSS (ASA here). It was computed and its SHA-256 logged (`eec4bb1a…`) before any training; see `e2t1_baseline_prereg.json`.

| Metric (T1-fraco, out-of-fold) | Model | Baseline (ASA) | Pre-registered requirement | |
|---|---|---|---|---|
| AUPRC | 0.00714 | 0.00109 | ≥ 1.5× baseline and ≥ 2× prevalence (0.00083) | ✓ 6.6× |
| S(50%), area to capture half the bodies | 11.7 % | 29.5 % | ≤ 0.5× baseline | ✓ 0.40× |
| 25 km blocks where model AUPRC > baseline | 32 / 41 | — | ≥ 2/3 | ✓ |

**Exploratory control (not pre-registered), local features only.** Same run without the 2 and 8 km context features ([`control_local_only/`](e2t1_small_intrusions/control_local_only/)):

| | AUPRC | S(50%) | Blocks won |
|---|---|---|---|
| Local only | 0.00284 (2.6×) | 19.2 % (0.65×) | 26 / 41 |

The local signature alone still clearly beats the baseline. The 2–8 km context roughly doubles the gain.

**Exploratory control (not pre-registered), exploration effort only.** The same run, with features built only from SIGMINE (ANM open data: current mining-right polygons in MG, downloaded 2026-12-13). The features are: inside a diamond title, diamond-title and all-title coverage in 0.5/2/8 km windows, and distance to the nearest diamond title ([`control_effort_only/`](e2t1_small_intrusions/control_effort_only/)).

| | AUPRC | S(50%) | Blocks won |
|---|---|---|---|
| Effort only | 0.00125 (1.15×) | 27.9 % | 19 / 41 |

The exploration footprint alone barely beats the baseline, so it does not explain the E2-T1 gain. Caveat: SIGMINE holds current processes, not the historical pre-discovery effort that the protocol's E7 requires.

**Exploratory, Pratinha I (blind anomaly) on the E2-T1 out-of-fold map.**

| | Model | ASA |
|---|---|---|
| Centre percentile | 73.7th | 13.5th |
| Max within 5 km, percentile | 99.9th | 94.9th |

The protocol's E5(a) check, which requires the centre in the top 0.5 %, is not met.

**Limitations.**
- Part of the context gain may reflect where kimberlite fields cluster. The effort-only control above argues against an exploration-footprint explanation, but the protocol's full E7 test (historical, pre-discovery effort) is not yet run.
- The T1 baseline and the T1-fraco definition were fixed and hashed on the day of the run, before training, not with the original protocol.
- Re-finding known intrusions is not the discovery of an economic deposit.

## Follow-up batch, protocol addendum v1.2 · pre-registered

[`followup_v1.2/`](followup_v1.2/)

`ADDENDUM_v1.2.md` and both scripts were hashed in `batch.sha256` (2026-12-13 22:06 UTC) before any run. Every listed run is reported. Labels, features, model, metrics, pass rule and the locked T1 baseline (`eec4bb1a…`; ASA: AUPRC 0.00109, S(50%) 29.5 %) are those of E2-T1.

| Run | Change from E2-T1 | AUPRC | S(50%) | Blocks won | Verdict |
|---|---|---|---|---|---|
| E2-T1 (reference) | — | 0.00714 | 11.7 % | 32 / 41 | PASS |
| SEED-1 | other fold and model seeds | 0.00479 | 14.2 % | 34 / 41 | PASS |
| SEED-2 | other fold and model seeds | 0.00547 | 13.2 % | 30 / 41 | PASS |
| ABL-MAG | without magnetic layers | 0.00114 | 39.9 % | 11 / 41 | FAIL |
| ABL-GAMMA | without eTh, K, eU | 0.00505 | 16.8 % | 26 / 41 | FAIL |
| ABL-DEM | without terrain | 0.00756 | 11.8 % | 31 / 41 | PASS |
| GEO-NS | train on N half, test on S (and reverse), 5 km buffer | 0.00132 | 37.1 % | 26 / 41 | FAIL |
| GEO-EW | train on W half, test on E (and reverse), 5 km buffer | 0.00115 | 33.7 % | 21 / 41 | FAIL |

**PROSPECTIVE.** Trained on all T1 bodies and complexes, the run lists the 20 strongest local maxima at least 2 km from any known body. The list is withheld. Its SHA-256 is `4b5d955ac75795c84dfc4a49497701a4ce3730568fe5e88c6e594f03cfd8e6af`. The list will be revealed after independent confirmation of any new body.

## Follow-up batch, protocol addendum v1.3 · pre-registered

[`followup_v1.3/`](followup_v1.3/)

`ADDENDUM_v1.3.md` and `v2_run.py` were hashed in `v2.sha256` (2026-12-14 00:29 UTC) before running. The runs add the SGB 1:1,000,000 lithostratigraphy: one-hot units covering ≥ 0.5 % of the AOI, plus distance to mapped contacts. The baseline is stricter: the best single layer among ASA, NSS, AM, eTh, K and eU. ASA remained the best (AUPRC 0.00109).

| Run | Setting | AUPRC | S(50%) | Blocks won | Verdict |
|---|---|---|---|---|---|
| KIMB-GEO | E2-T1 + geology, 25 km block CV | 0.00720 | 11.8 % | 31 / 41 | PASS |
| KIMB-GEO-NS | + geology, N/S halves | 0.00135 | 36.7 % | 24 / 41 | FAIL |
| KIMB-GEO-EW | + geology, E/W halves | 0.00105 | 38.6 % | 24 / 41 | FAIL |

The phosphate benchmark was dropped before running. Only 19 occurrences fall in the valid AOI, all at carbonatite complexes, and a single layer already reaches S(50%) ≈ 0.3 %.

**What the batches show.**
- E2-T1 is stable across seeds and when 1:1M geology is added.
- The magnetic layers are essential. Gamma-ray data contribute. The DEM does not.
- Models trained on one half of the area do not transfer to the other half, with or without geology. The demonstrated skill is within-province infill. Transfer is the main open problem.

**Exploratory (not pre-registered): SGB diamond occurrences.** These are the 48 occurrences in the valid AOI, never used in training. They are compared against the all-data prospective map.

| | Top 10 % of area | Top 20 % of area |
|---|---|---|
| Prospective map | 6 | 23 |
| ASA | 0 | 3 |
| Random expectation | 4.8 | 9.6 |

Of the 26 occurrences more than 2 km from any known body, 1 falls in the top 10 %.

## Robustness batch, protocol addendum v1.4 · pre-registered

[`robustness_v1.4/`](robustness_v1.4/)

`ADDENDUM_v1.4.md` and `v4_run.py` were hashed in `v4.sha256` before running. Same labels, features, locked baseline (ASA) and pass rule as E2-T1.

| Run | Change from E2-T1 | AUPRC | S(50%) | Blocks won | Verdict |
|---|---|---|---|---|---|
| ALG-GBM | gradient boosting only | 0.00728 | 14.3 % | 31 / 41 | PASS |
| ALG-RF | random forest only | 0.00719 | 11.9 % | 29 / 41 | PASS |
| ALG-LOGREG | logistic regression (linear) | 0.00152 | 27.1 % | 30 / 41 | FAIL |
| BLOCK-50 | 50 km CV blocks | 0.00347 | 19.1 % | 15 / 19 | FAIL (S50 0.65×) |

Both tree ensembles pass on their own; a linear model does not, so the gain depends on non-linear interactions. With 50 km blocks the model still beats the baseline on AUPRC (3.2×) and blocks won, but not on the area rule.

## Adjacent survey, Goiás 3066 (Faixa Brasília Sul), protocol addendum v1.5 · pre-registered

[`goias_3066_v1.5/`](goias_3066_v1.5/)

Hashed 2026-12-14 02:04 UTC before running. Survey 3066 is only distributed as colour GeoTIFFs; grids were decoded from the 39-class legends (validation in `decode_validation.json`). 92 T1-fraco bodies, defined relative to the decoded magnetic rank. Baseline: best single layer (high thorium in both runs).

| Run | AUPRC (model vs base) | S(50%) (model vs base) | Blocks won | Verdict |
|---|---|---|---|---|
| A, infill within 3066 | 0.000816 vs 0.000519 (1.57×) | 13.2 % vs 22.5 % (0.58×) | 7 / 11 | FAIL |
| B, transfer 3069 → 3066 | 0.000262 vs 0.000563 (0.47×) | 30.7 % vs 16.9 % | 8 / 11 | FAIL |

Within Goiás the model beats the best layer but misses two margins; with quantized inputs and few blocks it cannot separate a limit of the method from a limit of the data. Direct transfer fails, consistent with the GEO-NS/EW runs.

## Other commodities, Quadrilátero Ferrífero region (Codemig Área 2, central QF not covered), protocol addendum v1.6 · pre-registered

[`quadrilatero_v1.6/`](quadrilatero_v1.6/)

Hashed 2026-12-14 04:17 UTC, with baselines locked (`53c2973e…`) before training. Numeric Geosoft grids, 100 m, 35,172 km². Labels are SGB occurrences (deduplicated at 200 m). Same model, features, 25 km block CV and pass rule as E2-T1; baseline is the best single layer per commodity.

| Run | Occurrences | Baseline | AUPRC (model vs base) | S(50%) (model vs base) | Blocks won | Top 1 % of area (model vs base) | Verdict |
|---|---|---|---|---|---|---|---|
| FE iron | 230 | analytic signal | 0.01127 vs 0.00774 (1.46×) | 2.05 % vs 2.8 % | 7 / 22 | 78 vs 54 | FAIL |
| AU gold | 256 | magnetic field (low) | 0.00237 vs 0.00133 (1.78×) | 12.0 % vs 16.5 % | 22 / 28 | 23 vs 4 | FAIL (S50) |
| MN manganese | 232 | terrain | 0.00336 vs 0.0024 (1.40×) | 21.5 % vs 19.9 % | 16 / 25 | 31 vs 32 | FAIL |

Iron repeats the carbonatite pattern: itabirites are strongly magnetic and the analytic signal alone captures half the occurrences in under 3 % of the area. For gold the model concentrates far more occurrences in the highest-ranked area but does not halve S(50%).

## Overall picture

The model adds large value where the classical magnetic signal is blind (small, weakly magnetic intrusions: E2-T1, stable across seeds, tree algorithms and added geology). Where a single geophysical layer already resolves the target (large carbonatites, iron formations) there is little left to gain. Transfer between areas is the main open problem.
