# Goiás 3066 — E2-T1 second-province benchmark (addendum v1.5)
Pre-registered 2026-12-14T02:04:02Z; hashes verified after runs.
Baseline: best single layer (TH) in both runs.
- A GO-INFILL (within 3066): AUPRC 0.000816 vs 0.000519 (1.57x, pass); S50 0.132 vs 0.225 (ratio 0.58, needs <=0.5, fail); blocks 7/11 (needs 8, fail). FAIL.
- B TRANSFER 3069->3066: AUPRC 0.000262 vs 0.000563 (0.47x); S50 0.307 vs 0.169; blocks 8/11. FAIL.
Caveats: 3066 inputs are 39-class colour-legend ranks; T1-fraco defined relatively (92 bodies, 626 cells); only 11 blocks with bodies; A restarted once (CPU contention), scripts unchanged.
