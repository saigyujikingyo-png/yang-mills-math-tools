# Replay record and evidence boundaries

2026-12-09. Command executed in this directory:

```sh
python check.py > CHECK.log
```

Exit code **0**; result **PASS**. The seed is **391209**. Exact script,
result and log hashes, byte sizes, and Python/NumPy/SciPy versions are in
`CHECK-RECORD.json`. The file `CHECK-RESULT.json` keeps every numeric
record; `CHECK.log` is the actual replay stdout, not a reconstructed log.

## Exact arithmetic and integer geometry

| Check | Executed evidence |
|---|---|
| Full endpoint-source Gram | Four sources with exact rank three; all 15 principal minors of `C G-Gw` nonnegative; common exact null vector retained |
| Pointwise versus form order control | Exact `C=19/6`; the invalid form-order inference has witness `C-4=-5/6` |
| SO4 transverse dimension | Exact rational elimination of the displayed 9-by-9 minor gives determinant 16; tangent rank nine |
| Original four-dimensional geometry | 136,512 Wilson faces across four corridors with 4, 8, 34 and 54 anchors; no private-link cofacial violations |
| Staple count | Every selected private link has four original spatial and two temporal plaquettes |
| Negative geometry control | An adjacent-time private-link pair is correctly rejected |
| Adaptive support finite control | All 4,096 subsets of the 12 edges of the cube graph; 2,656 retained forests and minimal removed support five, equal to cycle rank |

The finite Gram and cube examples check algebraic claims. They are not
replacements for the actual Wilson proofs, which separately use positive
Haar conditional coordinates and the original gauge-invariant loops.

## Continuous floating diagnostics

| Check | Result |
|---|---|
| SO4 derivative | Finite-difference error below `5.01e-7`, consistent with step `1e-6` |
| SO4 zero family | 32 nearby continuous configurations; largest residual loss `4.10e-30` |
| Hopf pushforward normalization | Six field norms 0, 0.5, 2, 8, 32 and 128; 51,200 sphere quadrature nodes each; maximum normalization error below `6.0e-15` |
| Hopf circle integration | 2,048 points per fiber; maximum scaled integral discrepancy below `3.5e-16` |
| Independent root gauges | 80 continuous cases; maximum relative-residual covariance error below `4.1e-14` |
| Embedded Abelian axes | 25 continuous U(1) controls; largest common-axis loss below `2.5e-31` |
| Original tree/chord realization | 64 continuous SU(2) pairs; tree preservation and physical-swap error below `1.4e-15` |
| Growing-anchor budgets | 18 parameter pairs, beta from 1 through 4096 and p in 2,3,5; every stated tail and moment budget passed |

These floating calculations are diagnostics, not directed-rounding interval
certificates. The inequalities are justified by the proofs in the cards.
Random inputs are local Haar/algebra fixtures, not draws from the full
interacting Wilson Gibbs measure.

## Scope

No Lean run, external independent-model/human proof review, full
four-dimensional Gibbs sampling, actual target-spectrum interval
calculation or physical mass-gap certificate was executed here. Internal
cold reads and the specific repairs are recorded in `REVIEW.md`.

The script does not numerically optimize the global relative alignment
and then mistake local minima for its exact value. It checks analytic
residual identities, exact tangent ranks, proven constants and the
geometric conditions used by the uniform mathematical argument.
