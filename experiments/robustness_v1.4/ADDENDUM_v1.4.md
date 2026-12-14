# Protocol addendum v1.4 — robustness batch for E2-T1 (fixed before running; hashes in v4.sha256)
Written 2026-12-14. Same labels, features (32, no geology), metrics, criteria and locked baseline (ASA, sha256 eec4bb1a…) as E2-T1. All runs reported.
| # | Run | Change vs E2-T1 | Question |
|---|---|---|---|
| 1 | ALG-GBM | gradient boosting only (no RF) | does the result depend on the ensemble? |
| 2 | ALG-RF | random forest only | idem |
| 3 | ALG-LOGREG | logistic regression (linear, standardized features) | is a non-linear model needed? |
| 4 | BLOCK-50 | 50 km blocks instead of 25 km (same 5 folds, 5 km buffer) | robustness to block size / spatial leakage |
Criteria: same three E2-T1 criteria, reported per run.
