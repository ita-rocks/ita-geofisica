# Protocol addendum v1.6: E2-T1 method on iron, gold and manganese — Codemig Área 2 (Pitangui–São João del Rei–Ipatinga), Quadrilátero Ferrífero region

Written 2026-12-14, before any model training on these data. The SHA-256 of this file, of the scripts and of the locked-baseline file (`qf_prereg.json`) are written to `qf.sha256` with the UTC time before the runs. Each run is executed once and every run is reported whatever the outcome. Method, CV, seeds and pass rule are those of E2-T1 (`e2t1/e2t1_run.py`, protocol v1.1.3 §4.4). Only the changes this dataset and these commodities require are listed. Any later script change is logged in `qf_runlog.txt`; this file is not edited after hashing.

## Hypotheses (one per run)
- H-FE: on Área 2, the E2-T1 PU-bagging model on 32 multiscale geophysical features ranks SGB iron occurrences better than the best single geophysical layer, by the E2-T1 pass rule.
- H-AU: same for gold occurrences.
- H-MN: same for manganese occurrences (run only because it is eligible, ≥ 60 deduplicated points).

## Data (prepared before this addendum; no labels used; `scripts/qf_prep.py`, `prep.log`, `work/grid.json`)
- Codemig aerogeophysics Área 2 (LASA, Aug 2000 – Mar 2001; 250 m lines, 100 m nominal height). Geosoft compressed float grids, 62.5 m: Mag (TMI, IGRF removed), SIGN (analytic signal), K_PERC, Th_PPM, U_PPM, MDT. Read with `ita.geosoft_grd.read_grd` (repo ita-geofisica).
- CRS: Córrego Alegre / UTM 23S (EPSG:22523), central meridian 45° W (RF_Area2.pdf §2.2.8). Occurrence coordinates are WGS 84 (DATUM field) and are transformed with pyproj, as in E2-T1.
- Common grid: 100 m nodes, x0 = 453,900 E, ytop = 7,883,200 N, 3195 × 2445. Each layer resampled bilinearly with `ita.mag.resample_to` (mask from nearest source node).
- Itá magnetic products from the resampled Mag: `ita.mag.mag_products` with the 3069 settings (d_up = 100 m, complex64 FFT). NSS uses IGRF-14 inc/dec at the grid centre (−20.246, −43.912), h = 0.9 km, epoch 2000.8 (I = −31.08°, D = −21.23°). Because of memory, the FFT window is the 3148 central columns (13–3160); 261 Mag cells at the far W/E edges get no NSS/tilt and leave the valid mask. Check: Spearman(Itá ASA, SGB SIGN) = 0.948 on the eroded footprint.
- Valid mask = SIGN, Mag, Th, K, U, MDT, NSS and tilt all finite: 3,517,238 cells = 35,172 km² (lon −45.43 to −42.43, lat −21.35 to −19.16).
- Known coverage limit: the Área 2 footprint does NOT include the central QF (around Ouro Preto–Mariana–Itabirito–Santa Bárbara). Of the SGB points in a QF box (lon −44.4 to −43.0, lat −20.7 to −19.6), only 201/341 iron, 189/636 gold and 162/203 Mn are inside the valid mask. Results apply to the Área 2 footprint, not to the whole QF.

## Labels (`qf_prereg.json`, `qf_<RUN>_points.json`)
- Source: SGB ocorrências MG (`iron/in/ocorrencias_mg.geojson`, 7,562 points). All points inside the valid mask, any STATUS_ECONOMICO / IMPORTANCIA.
- FE: SUBSTANCIAS (comma list, case-insensitive) has an item containing "ferro", "hematita" or "itabirito" (only "Ferro" occurs). AU: "ouro". MN: "manganês"/"manganes".
- Dedupe: points sorted by OBJECTID; a point is dropped if it lies within 200 m of an already kept point (per commodity).
- Label = disk r = 150 m around each kept point (cell centres within 150 m), inside the valid mask (same as E2-T1).
- Counts (in valid → after dedupe → positive cells, prevalence, 25 km blocks with positives): FE 234 → 230 → 1637 cells (0.000465), 22 blocks; AU 261 → 256 → 1809 (0.000514), 28; MN 269 → 232 → 1635 (0.000465), 25. MN ≥ 60, so MN is run.
- All positives are used for training and evaluation (no "weak" subset: E2-T1's T1-fraco filter is specific to kimberlites).

## Features (32, as E2-T1)
8 layers, each raw plus uniform-filter means over 5, 21 and 81 cells (0.5 / 2.1 / 8.1 km; `mode='nearest'`, non-finite filled with the valid-mask median first):

| E2-T1 (3069) | Área 2 |
|---|---|
| log ASA | log10(clip(SIGN, 1e-5)) — SGB/Codemig analytic signal |
| log NSS | log10(clip(NSS, 1e-5)) — Itá, from Mag |
| tilt ASA | tilt of the ASA — Itá, from Mag |
| AM | Mag (TMI) |
| eTh, K, eU | Th_PPM, K_PERC, U_PPM |
| MDT | MDT |

No geology, no distance-to-occurrence features.

## Baseline (locked before training, `qf_prereg.json`, computed by `qf_run.py prereg`)
- Best single layer by pooled AUPRC on the full valid mask, among SIGN, Mag, Th, K, U, MDT, each in both orientations (value and −value): 12 candidates per run. This makes the baseline stronger, so the test stricter.
- Locked: FE = SIGN (+): AUPRC 0.00774, S50 0.0280. AU = Mag (−): AUPRC 0.00133, S50 0.1647. MN = MDT (+): AUPRC 0.00240, S50 0.1989.

## Model and validation (identical to E2-T1)
- PU bagging, 5 bags × (HistGBM 300 it, lr 0.05, 31 leaves, l2 1.0 + RF 150 trees, min leaf 5, balanced), 20,000 unlabeled per bag, 2 passes with 7.5 % spy exclusion (pass-1 top 7.5 % of unlabeled removed from the negative pool), seeds 100 + fold.
- Spatial CV: 25 km blocks (250 cells from the grid origin), 5 folds by seeded block permutation (seed 2026), 5 km exclusion buffer (`binary_dilation`, 50 iterations) around the test blocks. Out-of-fold scores for every valid cell.
- Runtime: E2-T1 took ~26 min on ~4 M cells; these runs have 3.5 M cells, so no negative subsampling beyond E2-T1's 20,000 per bag.

## Metrics
- Pooled AUPRC on positive cells; S50 = `baseline.area_to_capture` (fraction of the valid area, in decreasing score order, needed to contain 50 % of the positive cells; conservative ties); per-block AUPRC on 25 km blocks with positives and both classes.
- Secondary (not in the pass rule): top-x capture for x = 1 %, 5 %, 10 % — number of deduplicated occurrences whose cell score is high enough that the area with score ≥ it is ≤ x of the valid area (ties count against), model vs baseline.

## Pass rule (identical to E2-T1), per run
PASS only if all three hold:
1. AUPRC_model ≥ 1.5 × AUPRC_base and ≥ 2 × prevalence.
2. S50_model ≤ 0.5 × S50_base.
3. Model AUPRC > baseline AUPRC in ≥ 2/3 (rounded up) of the blocks that contain positives (and both classes).

## Runs (each once, sequentially, OMP_NUM_THREADS=2; `scripts/run_all.sh`)

| # | Run | Labels | Type |
|---|---|---|---|
| FE | iron | SGB Ferro, 230 points | Confirmatory |
| AU | gold | SGB Ouro, 256 points | Confirmatory |
| MN | manganese | SGB Manganês, 232 points | Confirmatory (eligible ≥ 60) |

Not in this addendum: seeds, ablations, other block sizes, prospective target lists, other Codemig areas (e.g. the central QF).
