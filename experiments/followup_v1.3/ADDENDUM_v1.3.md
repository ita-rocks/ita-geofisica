# Protocol addendum v1.3 — Itá v2 runs (fixed before running; hashes in v2.sha256)
Written 2026-12-14. All runs listed here are reported whatever the outcome.
Labels, metrics, criteria and model as E2-T1 (T1-fraco kimberlitic bodies, PU-bagging GBM+RF). New: SGB 1:1,000,000 lithostratigraphy
(GeoSGB litoestratigrafia_1000000, downloaded 2026-12-14) as one-hot units covering >= 0.5% of the AOI + distance to mapped contacts.
Baseline: best single layer among ASA, NSS, AM, eTh, K, eU (pooled AUPRC) — stricter than E2-T1's ASA/NSS-only baseline.
| # | Run | Setting |
|---|---|---|
| 1 | KIMB-GEO | E2-T1 + geology, 25 km block CV |
| 2 | KIMB-GEO-NS | geographic holdout N/S halves + geology |
| 3 | KIMB-GEO-EW | geographic holdout E/W halves + geology |
Dropped before running: phosphate benchmark (only 19 occurrences fall in the valid AOI, all at carbonatite complexes; single-layer baseline already S50 ≈ 0.3%) — not run.
