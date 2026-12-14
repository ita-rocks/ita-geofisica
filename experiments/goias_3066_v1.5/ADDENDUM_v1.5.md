# Protocol addendum v1.5: second-province benchmark of E2-T1 on GeoSGB 3066 (Faixa Brasília Sul)

Written 2026-12-14, before any model training on 3066 data. The SHA-256 of this file, of the scripts and of the locked-baseline file (`go3066_prereg.json`) are written to `go3066.sha256` with the UTC time, before runs A and B. Each run is executed once, and both are reported whatever the outcome. Protocol, model and pass rule are those of E2-T1 (v1.1.3 §4.4, `e2t1/e2t1_run.py`). Only the changes this survey requires are listed below.

## Data (already decoded before this addendum was written; no labels were used for decoding)
- Source: GeoSGB survey 3066, sheet `3011/22`, unshaded colour GeoTIFFs (Geosoft MapExport, 50 m). They hold 39-class equalized colour tables plus white (no data). Each layer is decoded exactly to its legend class index (`scripts/decode3066.py`), averaged in 2×2 blocks to 100 m, and turned into a percentile over the survey footprint.
- Grid: SAD69 / UTM 22S (from the `.ipj` file; TOWGS84 −66.87, 4.37, −38.52), cell 100 m, 2074 × 2402. Footprint: 49.38–47.13° W, 18.62–16.75° S, 33,208 km² valid.
- Decode validation (`work/decode_validation.json`):
  - 39 of 39 palette colours map one-to-one to legend boxes (max RGB residual 6.5).
  - Hue order of the legend and of the TIFF palette agrees with class order (Spearman 1.0).
  - Sheet 22 (UTM 22S) and sheet 23 (UTM 23S, the same survey) were decoded independently and compared after reprojection. Spearman: MAG 0.999, SIGN 0.996, TH 0.999.
  - Itá ASA from decoded MAG (legend-midpoint nT proxy) vs the SGB analytic signal (SIGN): Spearman 0.76 (0.81 at 1 km). For comparison, the rank-decoded 3069 ASA vs GT gave 0.71.
- Values are ranks, not physical units. The decoded MAG is quantized to 39 classes. NSS and tilt derived from it therefore carry quantization noise, but are kept: decode fidelity is comparable to the 3069 rank pipeline.

## Labels
- T1: Projeto Diamante Brasil layer 0 (`e2t1/in/kimberlitos.geojson`). Every body whose cell is inside the valid 3066 footprint counts, as a disk of r = 150 m. Lat/long are treated as WGS 84, as in E2-T1.
- Complexes of `baseline.CPX` whose disks intersect the footprint (Catalão I and II, G1) are T1 positives for training, are kept in one fold, and never enter T1-fraco.
- T1-fraco (3066 definition, rank-based): bodies whose decoded-MAG percentile peak-to-peak within an 11 × 11 window (±500 m) is below the median peak-to-peak of all T1 bodies in the footprint (strictly below). A pre-label count gave 184 bodies, median 0.182 and 92 T1-fraco bodies. The final counts are those in `go3066_prereg.json`. This definition differs from E2-T1 (< 100 nT on the numeric grid). It is a relative "weaker half" criterion, so it is not numerically comparable.

## Features (32, rank equivalents of E2-T1)
8 layers, each as a percentile over the 3066 valid footprint, plus uniform means over 5, 21 and 81 cells (0.5 / 2.1 / 8.1 km):

| E2-T1 (3069) | 3066 |
|---|---|
| log ASA | SIGN (SGB analytic signal, decoded) |
| log NSS | NSS (Itá, from decoded MAG proxy) |
| tilt ASA | tilt of ASA (Itá, from decoded MAG proxy) |
| AM | MAG (decoded) |
| eTh, K, eU | TH_PPM, K_PERC, U_PPM (decoded) |
| MDT | DTM (decoded) |

Itá products use `ita_mag.mag_products` with the 3069 settings: d_up = 100 m, IGRF 2006.0 at the grid centre (survey epoch not verified; this affects NSS only).

## Model, CV and metrics
- Model: identical to E2-T1. PU bagging, 5 bags × (HistGBM 300 it + RF 150 trees), 20,000 unlabeled per bag, 2 passes with 7.5 % spy exclusion, same seeds.
- Metrics: identical to E2-T1. Pooled AUPRC on T1-fraco cells, S(50 %) area-to-capture (`baseline.area_to_capture`), and per-block AUPRC on the 25 km blocks that contain T1-fraco cells.

## Baseline (locked before training, `go3066_prereg.json`)
- Best single layer by pooled AUPRC on the run's evaluation domain, among SIGN, MAG, TH, K and U (decoded percentiles).
- For MAG, TH, K and U both orientations are allowed (value and 1 − value), because kimberlites may be magnetic or radiometric lows. This makes the baseline stronger, so the test stricter. It is computed separately for runs A and B on their own evaluation domains.

## Pass rule (identical to E2-T1)
PASS only if all three hold:
1. AUPRC_model ≥ 1.5 × AUPRC_base and ≥ 2 × prevalence.
2. S_model(50 %) ≤ 0.5 × S_base(50 %).
3. Model AUPRC > baseline AUPRC in ≥ 2/3 of the blocks with T1-fraco bodies (and both classes present).

## Runs (each run once)

| # | Run | Setting | Type |
|---|---|---|---|
| A | GO-INFILL | 25 km blocks inside 3066, 5 folds (seed 2026), G1 kept in one fold, 5 km exclusion buffer. Train on 3066 labels and score out-of-fold. | Confirmatory (replication of E2-T1 in a 2nd province) |
| B | TRANSFER 3069→3066 | Train on all 3069 T1 bodies + complexes G1–G4 with E2-T1's crop/AOI/valid mask. The 3069 numeric grids (log ASA, log NSS, tilt, AM, eTh, K, eU, MDT) are percentile-normalized over the 3069 valid AOI, with the same multiscale means. Score 3066 once (no CV). Evaluation domain = 3066 valid minus the 3069 training domain dilated by 5 km, so any 3066 bodies inside it leave the evaluation. | Confirmatory (cross-province transfer) |

Known asymmetries in B, stated in advance:
- The 3069 ASA is Itá-computed from numeric AM, whereas the 3066 one is the SGB SIGN.
- The 3069 NSS and tilt come from numeric data, whereas the 3066 ones come from a quantized proxy.
- Percentile normalization removes level differences between surveys but not differences in texture or resolution.

Not in this addendum: seeds, ablations, prospective lists on 3066, or the other 3066 sheet as a separate run.
