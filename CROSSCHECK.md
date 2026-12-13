# Independent cross-check of the Itá magnetic core

Scope: `ita/geosoft_grd.py` (grid reader), `ita/mag.py` (FFT operators, ASA, tilt, NSS, Euler) and `ita/baseline.py`
(S(50%), A(x%), polygon-shift null), checked against **Harmonica 0.7.0** (Fatiando a Terra; with xrft 1.0.1 and verde 1.9.0)
and against closed-form point-dipole fields. Data: GeoSGB 3069 grids (see `results/data_manifest.json`).
Reproduce with `scripts/crosscheck_harmonica.py` and `pytest`.

**Summary.** The reader is bit-identical to Harmonica on all seven 3069 grids. On a real 51 × 51 km crop, upward continuation,
FFT derivatives, ASA and NSS agree with Harmonica to corr ≥ 0.99999 and ≤ 0.4 % RMS relative difference. Euler (SI = 2) on identical windows
agrees to a 0.014 % median depth difference. Against analytic dipoles, `ita.mag` errors are ≤ 1e-4 (derivatives,
continuation) and ≤ 7e-4 (NSS). No sign, axis, spacing or wavenumber-scaling error was found. The pre-registered results reproduce
bit for bit from the raw grids. One **data defect** in the SGB AM grid (a 96 000 nT spike between Serra Negra and Salitre) produces a visible
FFT ringing stripe. Removing it changes the pre-registered baseline S(50%) by ≤ 3.5 % and no p-value or saturation flag (§5.1).

## 1. Grid reader vs `harmonica.load_oasis_montaj_grid`

All seven grids (AM, GT, 1DV, eTh, Kperc, eU, MDT; Geosoft v2, float32, zlib blocks, ES = 1028, KX = 1, ROT = 0):

| Check | Result |
|---|---|
| Shape | 3607 × 3713 (both) |
| Dummy (NaN) mask | identical, 6,912,795 valid nodes |
| Max abs difference | **0.0** on every grid (bit-identical) |
| Georeferencing | SW node E 183200, N 7648500; NE node E 554400, N 8009100; spacing 100 m (both) |
| Orientation | `ita` row 0 = north; Harmonica northing ascending. Equal after a vertical flip |
| Cached arrays used for the published numbers | identical to a fresh read |

Synthetic tests (`tests/test_geosoft_grd.py`) extend this to float32/float64, int16/int32 with ZBASE/ZMULT, compressed and
uncompressed, KX = ±1 and dummy blocks.

## 2. Products vs Harmonica on a real crop

Crop: AM-3069 rows 1660–2172, cols 1000–1512 (512 × 512 nodes, 100 m; contains Araxá and Tapira), no dummies.
Metrics on the interior (64-cell border excluded). Harmonica inputs are mean-removed and symmetrically padded by 1/3 on each side.
`ita.mag` uses its own mirrored extension with a cosine taper to the next power of two.

| Product (real crop, interior) | corr | RMS diff | RMS diff / RMS | max abs diff | max diff / max |
|---|---|---|---|---|---|
| upward continuation +100 m (nT) | 1.00000 | 0.0117 | 6.6e-05 | 0.0477 | 1.4e-05 |
| d/dx east, FFT (nT/m) | 1.00000 | 0.000611 | 0.0021 | 0.00881 | 0.00086 |
| d/dy north, FFT (nT/m) | 0.99999 | 0.00189 | 0.0034 | 0.0136 | 0.00045 |
| d/dz (ita, z down) vs -harmonica d/dup (nT/m) | 1.00000 | 0.000117 | 0.00018 | 0.000475 | 1.7e-05 |
| d/dx east, harmonica finite-diff (nT/m) | 0.99944 | 0.0132 | 0.046 | 0.655 | 0.068 |
| d/dy north, harmonica finite-diff (nT/m) | 0.97474 | 0.14 | 0.29 | 8.86 | 0.37 |
| ASA d_up=0 vs harmonica TGA default (FD horiz.) | 0.99493 | 0.099 | 0.12 | 8.45 | 0.29 |
| ASA +100 m (ita mag_products) vs harmonica TGA of +100 m field, FFT | 1.00000 | 9.17e-05 | 0.00019 | 0.000573 | 5.1e-05 |
| ASA +100 m (ita mag_products) vs harmonica TGA of +100 m field, default | 0.99941 | 0.0183 | 0.039 | 1.63 | 0.14 |
| tilt of TMI (rad), ita vs -harmonica tilt_angle | 0.98297 | 0.153 | 0.19 | 1.46 | 0.93 |
| tilt of ASA (rad), ita mag_products vs harmonica-built | 0.99898 | 0.0369 | 0.039 | 1.27 | 0.81 |
| NSS d_up=0 (nT/m) vs harmonica-derived tensor | 1.00000 | 0.00276 | 0.0028 | 0.0234 | 0.00067 |
| NSS +100 m (ita mag_products) vs harmonica-derived tensor | 0.99999 | 0.00226 | 0.0042 | 0.0187 | 0.0016 |

Conventions:
- `ita.mag` uses **z positive down**: `dz = F⁻¹[|k| F(T)]`. Harmonica's `derivative_upward` uses the kernel (−|k|)ⁿ, so `dz = −d/dup`.
- Tilt follows Miller & Singh (1994), positive over the source: `atan2(∂T/∂z↓, |∇ₕT|)`. Harmonica's `tilt_angle` uses ∂T/∂up and
  has the opposite sign; the table compares `ita` with −Harmonica.
- x = east, y = north. The y wavenumber is negated because grid rows run north → south. The `d/dy` row (corr 0.99999) confirms the sign.
- Units: nT, nT/m, rad. ASA = √(Tx² + Ty² + Tz²).

Rows with lower agreement (finite-difference rows, both tilt rows) reflect Harmonica's default **finite-difference** horizontal
derivatives (`xarray.differentiate`). These attenuate wavelengths near the 200 m Nyquist limit, and the effect is strongest across the
400 m N–S line spacing. With FFT horizontals the agreement is at round-off level. Tilt is undefined where |∇ₕ| and ∂z both
vanish, so its max difference is dominated by a few such nodes.

**NSS.** The independent NSS builds a pseudo-potential `Φ = F⁻¹[F(ΔT)/Θf]` with xrft frequencies and takes all
second derivatives with Harmonica's FFT kernels in the (east, north, up) frame. μ = √(−λ₂² − λ₁λ₃) (Pilkington & Beiki 2013).
NSS is invariant to the z-axis sign. Agreement: corr 1.00000 / 0.99999, RMS relative difference 0.3–0.4 %.

## 3. Closed-form dipoles

Point dipole 600 m below a 256 × 256 grid (50 m), field I −28.53°, D −20.50° (IGRF-14 at the window centre, 2006.0). Two cases:
induced magnetisation and remanent magnetisation (I +45°, D +60°). Truth is from finite differences (δ = 0.5 m) of the closed-form field,
evaluated on the interior (32-cell border excluded).

| Case | Quantity | ita.mag RMS rel. error | Harmonica RMS rel. error |
|---|---|---|---|
| induced | dx | 1.1e-06 | 2.6e-03 |
| induced | dy | 1.4e-06 | 2.4e-03 |
| induced | dz | 9.5e-05 | 1.9e-04 |
| induced | up100 | 4.8e-05 | 9.5e-05 |
| induced | nss | 6.7e-04 | 3.4e-03 |
| induced | ASA | 2.3e-05 | — |
| remanent_I+45_D+60 | dx | 1.2e-06 | 2.3e-03 |
| remanent_I+45_D+60 | dy | 1.3e-06 | 1.8e-03 |
| remanent_I+45_D+60 | dz | 8.0e-05 | 3.5e-04 |
| remanent_I+45_D+60 | up100 | 4.1e-05 | 1.8e-04 |
| remanent_I+45_D+60 | nss | 4.2e-04 | 3.0e-03 |
| remanent_I+45_D+60 | ASA | 2.3e-05 | — |

For the dipole, the analytic tensor reproduces NSS = 3 μ₀ m / (4π r⁴) to 1e-6 for both magnetisation directions. `ita.mag` recovers it
to ≤ 7e-4 RMS relative error, with the NSS peak directly above the source. The ASA peak is offset by 140–210 m, as expected for
a 3D source. Euler with SI = 3 on the same field recovers the 600 m depth to < 3 % (`tests/test_analytic.py`).

## 4. Euler deconvolution, SI = 2

Same crop and windows (10 × 10 nodes, step 5), field continued +200 m first. Depth is measured from the original sensor plane.
Acceptance: z₀ > 0, σz/z₀ ≤ 0.15, solution inside the window. Harmonica: `EulerDeconvolution(structural_index=2)` per window, using its
own continuation and derivatives; depth = −upward coordinate.

| Derivatives used by Harmonica | windows | accepted ita / hm / both | Jaccard | depth corr | median depth ita / hm (m) | median abs rel. depth diff | p95 | median xy diff (m) |
|---|---|---|---|---|---|---|---|---|
| harmonica default (FD horizontal, FFT vertical) | 10201 | 2142 / 2045 / 2016 | 0.929 | 0.99967 | 496.7 / 494.0 | 0.008 | 0.046 | 16.5 |
| harmonica all-FFT | 10201 | 2142 / 2140 / 2135 | 0.994 | 0.99998 | 502.4 / 501.9 | 0.00014 | 0.0034 | 0.3 |

## 5. Audit of the code and the baseline

| Item | Finding |
|---|---|
| Axis order, grid spacing | Correct. Row 0 = north; x = east; the same `cell` is used for kx and ky (square 100 m nodes) |
| FFT wavenumber sign and scale | Correct (k = 2π·fftfreq(n, cell); ky negated for north-down rows). Verified analytically and against Harmonica |
| Padding | Mirrored extension + cosine taper to the next power of two (≥ 15 % per side). More accurate than symmetric padding on the dipole tests |
| Dummy / NaN | Dummies → NaN; nearest-neighbour fill before every FFT; the mask is re-applied to every product. Validation uses a core eroded by 2 km |
| CRS | Grids in Córrego Alegre / UTM 23S (EPSG:22523), as in the survey report. AOI and complex centres are transformed with pyproj from WGS 84 |
| IGRF direction for NSS | IGRF-14 (DGRF) 2006.0 at 0.9 km at the window centre: I −28.53°, D −20.50° |
| S(50%) | Re-implemented independently (full sort + cumulative count). Equal to the published value for all 12 group × score pairs (max abs diff 0.0) |
| Ties | Conservative and random tie-break versions are identical on these continuous scores |
| Polygon-shift null | Implements the protocol (rigid translation + rotation, inside the AOI, no overlap with other groups, same score map). On a synthetic uninformative map p is uniform-like; on an informative map p = 0 (`tests/test_baseline.py`). Shifted copies may overlap the group's own true position, which makes the test conservative. p = 0 with 500 draws means **p < 0.002**, as the protocol defines p as the fraction of draws with S ≤ observed |
| Float32 FFT in the published run | Float64 recomputation (`scripts/check_fp64.py`): see the table below. Every S(50%), A(x%) and p-value is unchanged. Pratinha I centre percentile changes in the 6th decimal |
| Reader (latent, not affecting 3069) | **Fixed**: the SF sign flag was ignored (signed int32 / unsigned int16 grids would have been mis-decoded); KX = −1 grids returned swapped DE/DV spacings; rotated grids were silently treated as unrotated (now refused). 3069 output is unchanged (bit-identical) |

| Map | max abs diff | max diff / p99 | RMS diff / RMS |
|---|---|---|---|
| ita_asa | 4.6e-05 | 5.8e-05 | 1.6e-07 |
| ita_asa_up0 | 0.00012 | 7.3e-05 | 1.9e-07 |
| ita_nss | 9.2e-05 | 0.00011 | 1e-06 |
| ita_tiltasa | 0.01 | 0.0067 | 1.6e-05 |

### 5.1 Data defect: spike in the SGB AM grid between Serra Negra and Salitre

AM-3069 has a cluster of nodes at rows 1125–1140, cols 1268–1291 (E ≈ 310–312 km, N ≈ 7896 km; between Serra Negra and Salitre I, ~11 km SSE of the Serra Negra centre and ~6 km N of
the Salitre I centre, outside both discs). There the field jumps **−16 540 → +79 759 nT between adjacent nodes** (a 96 299 nT step in 100 m), surrounded by values near −4 000 nT.
That is more than three times the ambient field (~23 400 nT). The SGB total-gradient grid peaks there at 1 267 nT/m, so the defect is in the distributed AM grid,
not in the reader (Harmonica reads the same values). A plausible origin is spline overshoot of the bidirectional gridding
(BIGRID) across the extreme gradients of the complex; this is not established.

Effect on FFT products: Gibbs ringing along the N–S column through the whole processing window, visible as a thin N–S stripe at
E ≈ 311 km in the ASA and NSS maps. Along that column the median ASA (+100 m) is 3.2× its neighbours, the uncontinued ASA 33×, and NSS 2.8×.
The stripe crosses the Salitre I and Tapira discs.

`ita.mag.despike` is an **optional** robust filter: |AM − 5×5 median| > 5 000 nT and > 10 × local MAD, dilated by one cell,
refilled by minimum curvature with tension. On the full processing window it flags only this cluster (142 nodes) and removes the stripe
(column/neighbour ratio 0.96–1.08). The **published, pre-registered numbers were computed without it and remain the reference
in `results/`**. The despiked run is in `results/sensitivity_despike/` (`python scripts/02_process.py <work> --despike`).

| Score | Group | S(50%) published | S(50%) despiked | p published | p despiked | A(2%) published → despiked |
|---|---|---|---|---|---|---|
| B · ASA (+100 m) | G2 | 0.00550 | 0.00546 | 0.002 | 0.002 | 0.679 → 0.673 |
| B · ASA (+100 m) | G3 | 0.01302 | 0.01295 | 0.000 | 0.000 | 0.678 → 0.680 |
| B · ASA (+100 m) | G4 | 0.00458 | 0.00452 | 0.000 | 0.000 | 0.863 → 0.864 |
| B′ · NSS (+100 m) | G2 | 0.00466 | 0.00452 | 0.002 | 0.002 | 0.729 → 0.701 |
| B′ · NSS (+100 m) | G3 | 0.01489 | 0.01469 | 0.000 | 0.000 | 0.624 → 0.629 |
| B′ · NSS (+100 m) | G4 | 0.00462 | 0.00446 | 0.000 | 0.000 | 0.892 → 0.895 |
| ASA, no continuation (suppl.) | G2 | 0.00797 | 0.01059 | 0.000 | 0.002 | 0.635 → 0.578 |
| ASA, no continuation (suppl.) | G3 | 0.02630 | 0.02434 | 0.002 | 0.002 | 0.414 → 0.441 |
| ASA, no continuation (suppl.) | G4 | 0.00751 | 0.00658 | 0.000 | 0.000 | 0.738 → 0.749 |
| SGB total-gradient grid (reference) | G2 | 0.01025 | 0.01025 | 0.002 | 0.002 | 0.577 → 0.577 |
| SGB total-gradient grid (reference) | G3 | 0.02247 | 0.02247 | 0.002 | 0.002 | 0.463 → 0.463 |
| SGB total-gradient grid (reference) | G4 | 0.00608 | 0.00608 | 0.000 | 0.000 | 0.769 → 0.769 |

| Pratinha I percentile | published | despiked |
|---|---|---|
| B_Ita_ASA | 0.1347 | 0.1358 |
| B_Ita_ASA_max5km | 0.9490 | 0.9491 |
| B_SGB_GT | 0.0964 | 0.0964 |
| B_SGB_GT_max5km | 0.9749 | 0.9749 |
| B_Ita_ASA_up0 | 0.1207 | 0.1207 |
| B_Ita_ASA_up0_max5km | 0.9711 | 0.9732 |
| Bp_Ita_NSS | 0.2734 | 0.2760 |
| Bp_Ita_NSS_max5km | 0.9540 | 0.9544 |

| Validation vs SGB total gradient | published | despiked |
|---|---|---|
| spearman | 0.9412 | 0.9442 |
| pearson | 0.9094 | 0.3374 |
| rms_nT_m | 1.56 | 2.044 |
| median_ratio | 0.6659 | 0.6649 |
| up0_spearman | 0.9588 | 0.9678 |
| up0_pearson | 0.9508 | 0.3748 |
| up0_rms_nT_m | 0.8651 | 1.987 |
| up0_median_ratio | 1.043 | 1.043 |
| euler_n | 2.827e+04 | 2.828e+04 |
| euler_depth_q_m (25/50/75 %) | 303 / 428 / 623 | 303 / 428 / 623 |
| Euler near Serra Negra: n, median depth (m) | 43, 977 | 42, 973 |
| Euler near Salitre I: n, median depth (m) | 17, 988 | 13, 680 |
| Euler near Salitre II: n, median depth (m) | 3, 1586 | 3, 1602 |
| Euler near Salitre III: n, median depth (m) | 6, 264 | 6, 264 |
| Euler near Araxá: n, median depth (m) | 22, 702 | 22, 702 |
| Euler near Tapira: n, median depth (m) | 60, 670 | 60, 670 |
| Euler near Pratinha I: n, median depth (m) | 145, 498 | 145, 498 |

The Pearson and RMS figures of the validation are dominated by the spike cells. The SGB grid contains the spike; the despiked map does not.
Excluding a 2 km buffer around the cluster:

| Excluding a 2 km buffer around the spike (2744 cells) | published | despiked |
|---|---|---|
| ASA +100 m spearman | 0.9411 | 0.9441 |
| ASA +100 m pearson | 0.964 | 0.9642 |
| ASA +100 m rms | 0.2008 | 0.2007 |
| ASA +100 m median_ratio | 0.6658 | 0.6648 |
| ASA no continuation spearman | 0.9587 | 0.9677 |
| ASA no continuation pearson | 0.9386 | 0.996 |
| ASA no continuation rms | 0.1823 | 0.0478 |
| ASA no continuation median_ratio | 1.043 | 1.043 |

Reading: for the pre-registered baselines B (ASA +100 m) and B′ (NSS +100 m), S(50%) changes by 0.5–3.4 % relative, and every p-value,
saturation flag and conclusion is unchanged. The supplementary uncontinued ASA is the most affected (G2 0.00797 → 0.01059). Its
agreement with the SGB total gradient away from the spike improves to Pearson 0.996 and RMS 0.048 nT/m. Euler solutions near Salitre I
change (17 → 13, median depth 988 → 680 m). All other complexes are unchanged or nearly so.
