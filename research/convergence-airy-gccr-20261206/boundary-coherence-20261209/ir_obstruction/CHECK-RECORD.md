# Executed check record and interpretation

2026-12-09. Script: `checks.py`; deterministic seed `2026120917`.

The command completed with `checks.json.status == "PASS"`, identical JSON
in `checks.log`, and empty `checks.stderr`:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python checks.py > checks.log 2> checks.stderr
```

Environment: Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0.
No parameter was fitted to the proof bound and no failed case was dropped.
This is not a claim of interval or exact-arithmetic continuous spectra.

The final replay completed in **3.0864 seconds** on this environment, exited
zero, and reproduced the original standard output byte for byte. See
`REPLAY-TIMING.json`, `checks-replay.log`, and `checks-replay.stderr`.
Allow roughly 3–10 seconds on a similar environment. Its initially attempted
timing wrapper failed because `/usr/bin/time` is absent; that launch performed
no mathematics and counts zero. The original error and empty stdout are
preserved as `timing-launch-unavailable.stderr` and
`timing-launch-unavailable.log`. The successful timing used Python's
`time.perf_counter` and `subprocess.run` around the same command, with no
change to tests, thresholds, seed or computation.

## What each count checks

* **17,408 exact integer face incidences.** Tori of periods 8 and 16;
  32 and 128 chosen switches. Each switch flips one L normal link;
  selected face signs form the identity matrix over Z2. The number is
  `32^2+128^2`, not the number of independent random fields.
* **96 continuous single-square cross-window checks.** Six beta values
  `2,4,8,16,32,64`, four spectral fractions, all 16 ordered window pairs
  at each coupling. Character fusion integrates the actual continuous
  SU(2) magnetic matrix, not a finite group. Each reported `Cgrid` is
  fitted only to that displayed finite grid and is NOT the uniform
  inherited theorem constant. Exact charge-probability preservation and
  the algebraic sign reversal are separately checked.
* **4,293 exact Fraction center-Fourier assertions.** `b=1,...,5`, three
  rational spectral ratios. The disclosed synthetic tensor PSD operator
  checks orbit sums, phase Rayleigh values and the optimized inequality.
  This tests algebra only; it is not claimed to be a Wilson measure.
* **288 exact rank-capture inequalities.** 48 finite representation/
  multiplicity lists at six ranks. **32 floating checks** additionally
  construct pure Gauss singlets with nontrivial multiplicities, trace one
  side, and compare the complete singular values.
* **64 exact SymPy assertions.** The direct rational complex determinant
  of the two-time Gaussian quadratic form agrees with the positive block
  determinant, and is at least one, at dimensions 1 through 4.
* **255 Gaussian checks.** 240 Frobenius/log-determinant inequalities,
  8 independent 64-by-64 Gauss–Hermite integrations of the positive
  conditional Gaussian expression (absolute tolerance `3e-13`), and
  7 complete centered-source soft-mode losses. The additional printed
  growing-dimension table is descriptive and adds no test count.

Total reported assertions across these labeled categories: **22,436**.
The count aggregates different scopes; it is not a common probabilistic
sample size and is not evidence of 22,436 independent theorems.

## Continuous square tail and floating floor

The matrix uses probability Haar characters, the true magnetic multiplier
`exp[-beta(1-Re U)]`, and kinetic factors
`c_n=I_(n+1)(beta)/I_1(beta)`. For cutoff R, the full omitted operator norm
has the analytic cap

`||G - P_R G P_R|| <= 2 c_(R+1)^2`,

because `G=D M D`, `D_nn=c_n^2`, `||M||<=1`, and `||D||<=1`.
The script evaluates the cap in floating arithmetic; it is not an outward-
rounded enclosure. Perron and Rayleigh values use that same actual finite
graph normalization. No four-dimensional spectral assertion is inferred.

| beta | Character cutoff | Second ratio | Center-phase Rayleigh | Interpretation |
|---:|---:|---:|---:|---|
| 2 | 27 | 0.0219119 | 0.897610 | Finite graph diagnostic |
| 4 | 34 | 0.0391169 | 0.253243 | Finite graph diagnostic |
| 8 | 44 | 0.0334061 | 0.00251958 | Finite graph diagnostic |
| 16 | 58 | 0.0311884 | 7.34073e-8 | Finite graph diagnostic |
| 32 | 78 | 0.0302657 | 1.45276e-17 | Floating cancellation floor |
| 64 | 106 | 0.0298408 | 4.64377e-17 | Floating cancellation floor |

Every row has exactly identical coefficient-squared charge probabilities
before and after the center phase. The last two tiny positive outputs are
not certified rates or certified strict positivity. Tail caps are far below
roundoff; that does not remove floating error in the computed matrix or
eigenvectors. The actual four-dimensional analytical IR1 theorem has only
the proved polynomial upper bound under its inherited contract.

## Proof and review boundaries

Analytical full-window estimates and thermal occupation are not statistically
tested by the script. They are explicit inherited hypotheses. The full
Gaussian result is proved analytically and checked separately; it is not a
replacement for interacting Wilson dynamics. Same-team cold reading is
logged separately and does not count as independent-model or external audit.
