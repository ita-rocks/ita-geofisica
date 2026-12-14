# ita-geofisica

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25179081-blue)](https://doi.org/10.5281/zenodo.25179081)
[![Preprint](https://img.shields.io/badge/EarthArXiv-10.31223%2FX5HJ90-orange)](https://doi.org/10.31223/X5HJ90)

Preprint: Pedroso, R. (2026). *A pre-registered baseline for carbonatite-complex prospectivity in the Alto Paranaíba Igneous Province from public airborne magnetic data (GeoSGB Área 7).* EarthArXiv. https://doi.org/10.31223/X5HJ90

**Open scientific core of [Itá](https://ita.rocks): magnetic processing, a verified Geosoft grid reader and the pre-registered
GeoSGB 3069 baseline benchmark for the Alto Paranaíba carbonatite province (Minas Gerais, Brazil).**

**Pre-registered model tests:** see [`experiments/`](experiments/). Headline: on 417 small, weakly magnetic intrusions, the model captures 149 in the top 5 % of the area versus 0 for the analytic signal (AUPRC 6.6×, area to half the bodies 11.7 % vs 29.5 %), stable across seeds, tree algorithms and added geology. Every run, including the failures, is reported.

![ASA over the GeoSGB 3069 survey with the known complexes](results/figures/asa_aoi.png)

## What and why

Itá ranks ground by how likely it is to host a critical-mineral deposit. Before any model is trained, the methodology
([protocol v1.1.3](protocol/ita-metodologia-v1.1.3.md), SHA-256 `a773fd3c…dc534`) fixes the opponent the model must beat. That opponent is
the plain magnetic anomaly, ranked from strongest to weakest. This repository computes that opponent on public data, end to end. It reads
the Serviço Geológico do Brasil (SGB) aeromagnetic grid of survey 3069 (≈35 000 km² inside the area of interest) and derives
the analytic signal amplitude (ASA) and the normalized source strength (NSS). It then measures how much of the area must be
searched, in decreasing score order, to cover half of each known carbonatite complex. The smaller that area, the stronger the baseline.
Every number below is reproducible from the raw grids with the scripts in `scripts/`. Every operator is cross-checked against
[Harmonica](https://www.fatiando.org/harmonica) and closed-form solutions ([CROSSCHECK.md](CROSSCHECK.md)).

## Results · pre-registered baseline (protocol §3.3.6, §4.4)

S(50%) is the **area-to-capture**: the smallest fraction of the area of interest (AOI ∩ survey 3069 = 34,934 km², 100 m cells),
taken in decreasing score order, that contains 50 % of a group's complex polygons. S\* is the value for a perfect ranking.
p is the polygon-shift null: the group's polygons are moved rigidly to 500 random positions on the same map, and p is the fraction of positions that do at least as well.
Saturated means S ≤ 2 × S\*; the protocol then makes the model-vs-baseline comparison uninformative for that group.

| Group | Polygon area (km²) | B · ASA, S(50%) | p | B′ · NSS, S(50%) | p | SGB total-gradient grid, S(50%) | Perfect S\* | Saturated |
|---|---|---|---|---|---|---|---|---|
| G2 · Serra Negra + Salitre I–III | 94.8 | **0.55 %** (192 km²) | 0.002 | **0.47 %** (163 km²) | 0.002 | 1.03 % | 0.136 % | no |
| G3 · Araxá | 15.9 | **1.30 %** (455 km²) | < 0.002 | **1.49 %** (520 km²) | < 0.002 | 2.25 % | 0.023 % | no |
| G4 · Tapira | 35.0 | **0.46 %** (160 km²) | < 0.002 | **0.46 %** (161 km²) | < 0.002 | 0.61 % | 0.050 % | no |

- G1 (Catalão I–II) lies outside survey 3069 (it is in the Faixa Brasília Sul survey, 3066) and is not evaluated here.
- All three groups are captured far better than chance (p < 0.01). None is saturated: B and B′ need 3.4–66× the
  area of a perfect ranking, so the protocol's model-vs-baseline test (E2) remains informative on all three.
- Against the E1 threshold (S ≤ 0.5 % of the AOI and p ≤ 0.05), the magnetic baseline alone meets it in G4 (ASA, NSS) and in G2 (NSS), but not in G3.
- **Pratinha I** (blind target, sanity check E5): at its nominal centre the ASA ranks at the 13.5th percentile of the AOI and NSS at the
  27.3th. The maximum within 5 km reaches the 94.9th (ASA) and 95.4th (NSS) percentile.
- Validation of the processing against the SGB total-gradient grid (2 km inner core, 3,771,614 nodes): Spearman 0.959
  without continuation and 0.941 with the +100 m continuation used by the baseline.

![Area-to-capture curves](results/figures/s_curves.png)

Full tables (A(0.25/0.5/2 %), tie handling, per-complex percentiles, Euler depths): `results/baseline_B.json`, `results/validation.json`.

## Cross-check (summary of [CROSSCHECK.md](CROSSCHECK.md))

| Check | Result |
|---|---|
| Grid reader vs `harmonica.load_oasis_montaj_grid`, 7 grids | bit-identical values, NaN masks and georeferencing |
| Continuation, ∂x, ∂y, ∂z, ASA, NSS vs Harmonica (FFT), real 51 × 51 km crop | corr ≥ 0.99999, RMS rel. diff ≤ 0.4 % |
| Euler SI = 2 vs `harmonica.EulerDeconvolution`, identical windows | 99.4 % same accepted windows, median depth diff 0.014 % |
| Derivatives, continuation, NSS vs closed-form dipoles | RMS rel. error ≤ 1e-4 (derivatives), ≤ 7e-4 (NSS = 3μ₀m/4πr⁴) |
| S(50%) vs an independent brute-force implementation | identical for all 12 group × score pairs |
| Single- vs double-precision FFT | no change in any S(50%), A(x%) or p-value |
| Full pipeline from the raw grids | reproduces the published JSON bit for bit |

The SGB AM grid contains one spike (a 96 000 nT step between adjacent nodes, between Serra Negra and Salitre). FFT operators
turn it into the thin N–S stripe visible at E ≈ 311 km. The baseline was pre-registered without despiking and is reported as such.
An optional despike (`--despike`) removes the stripe and changes the baseline S(50%) by 0.5–3.4 % relative, with no change in any p-value
or saturation flag (CROSSCHECK.md §5.1, `results/sensitivity_despike/`).

## Survey 3069 (source data)

| | |
|---|---|
| Survey | Levantamento Aerogeofísico de Minas Gerais, Área 7 (Patos de Minas–Araxá–Divinópolis); CODEMIG/SEDE-MG with MME/CPRM; flown 14 Feb – 31 Oct 2006 |
| Lines | flight lines N–S at 400 m; tie lines E–W at 8 km; 185 265 line-km; nominal height 100 m (±15 m) |
| Magnetometer | Scintrex CS-2 caesium, 20 Hz (~3.9 m); diurnal base level 23 386 nT |
| Gamma | Exploranium GR-820, 256 channels, 1 Hz; IAEA TRS-323 |
| Processing (SGB) | Geosoft XLEVEL tie-line levelling, Butterworth/directional-cosine micro-levelling; IGRF 2005 at 1 000 m updated to 2006.479 |
| Grids | 100 m; magnetics by bidirectional spline (BIGRID), gamma by minimum curvature; Córrego Alegre / UTM 23S (EPSG:22523) |
| Files used | AM (nT), GT (nT/m), 1DV, eTh, Kperc, eU, MDT — SHA-256 in `results/data_manifest.json` |

## Reproduce

Raw SGB data are not redistributed here. Download them from the SGB portal:

1. Go to [geosgb.sgb.gov.br](https://geosgb.sgb.gov.br) → Downloads → *Levantamentos Geofísicos e Produtos Associados*.
2. Select project **3069 · Área 7 – Patos de Minas – Araxá – Divinópolis** and download the **Grids** folder
   (`AM-3069.grd`, `GT-3069.grd`, `1DV-3069.grd`, `eTh-3069.grd`, `Kperc-3069.grd`, `eU-3069.grd`, `MDT-3069.grd`).
3. Run:

```bash
pip install -e ".[figures,test]"          # numpy, scipy, pyproj, ppigrf, matplotlib, pytest
scripts/reproduce.sh "/path/to/3069 - Area 7 - Patos de Minas – Araxa – Divinopolis/Grids" work/3069
pytest                                    # 39 tests: analytic, reader, baseline, pipeline
pip install -e ".[crosscheck]" && python scripts/crosscheck_harmonica.py work/3069
```

`reproduce.sh` checks the SHA-256 of every grid, recomputes all products and compares the JSON outputs with `results/`.
Runtime is a few minutes on 2 CPU cores, with 8 GB RAM (single-precision FFT on a 4096² padded window).

## Contents

```
ita/mag.py           FFT operators (continuation, derivatives, ASA, tilt of the ASA), NSS, Euler, IGRF-14,
                     XYZ reading, levelling, micro-levelling, gridding, stitching, optional despike
ita/geosoft_grd.py   Geosoft GRD v2 reader (compressed / uncompressed, all element types, KX = ±1)
ita/baseline.py      AOI, complex inventory, S(q), A(x%), polygon-shift null, Pratinha I
scripts/             01_grids → 02_process → 03_baseline → 04_figures; crosscheck_harmonica; check_fp64
tests/               closed-form dipoles, reader vs Harmonica, baseline metrics, pipeline self-tests
protocol/            methodology v1.1.3 and its SHA-256
results/             baseline_B.json, validation.json, crosscheck.json, CROSSCHECK.md, figures/, sensitivity_despike/
```

Conventions: x = east, y = north, z positive **down**; grids stored with row 0 = north; ASA = √(Tx² + Ty² + Tz²);
tilt after Miller & Singh (1994); NSS after Pilkington & Beiki (2013); Euler after Reid et al. (1990).

## Protocol

[`protocol/ita-metodologia-v1.1.3.md`](protocol/ita-metodologia-v1.1.3.md) (Portuguese) ·
SHA-256 `a773fd3cc8b980cea54a8772b8a9527e3c78dcd25a803e0d8b335ade9addc534` (verify with `cd protocol && sha256sum -c *.sha256`).
The baseline numbers above were fixed under this hash, before any model training.

## License and citation

MIT (see `LICENSE`). Cite with `CITATION.cff`. Source data: Serviço Geológico do Brasil (GeoSGB), survey 3069.
More at [ita.rocks](https://ita.rocks).
