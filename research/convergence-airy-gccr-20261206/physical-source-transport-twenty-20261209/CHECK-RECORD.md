# Actual execution and verification boundary

Date: 2026-12-09. Root freshly replayed all four unchanged programs in
separate temporary directories through [run_checks.py](run_checks.py).
All four exited zero, produced PASS reports, and had empty stderr.
Their original/copy SHA-256 values agreed before and after execution.
The root runner's own stderr was also empty.

## Fresh replay

| Stream | Script SHA-256 | Observed time | Result |
|---|---|---:|---|
| L | 8225a73283b2ac485b8f7bf494cd3fed9c63f9e864efb33df1d437b9515b0b5a | 1.356249 s | PASS |
| EX | 7ca4a14044e0fd9374c96709e29a2fa1e477a97cfaf410ae7dea7c28e58a048b | 3.277408 s | PASS |
| IC | 41887be8d25bb845b16ff4701d457a362d43960b132cc99329490d00894d914c | 3.861105 s | PASS |
| T | 694b591482893dd74ff05bbd0f0eb3a30475788f8b9c5a0ff8a11546f3955dbf | 7.234827 s | PASS |

Timings are execution observations, not performance claims. The complete
commands, environment, output/report hashes and return codes are in
[REPLAY.json](REPLAY.json). Python 3.12.16; NumPy 2.3.5; SciPy 1.17.0;
SymPy 1.14.0; mpmath 1.3.0. Python isolation and assertions were enabled;
BLAS thread counts were set to one.

## What each program actually checks

| Chain | Exact finite evidence | Separately labelled diagnostics |
|---|---|---|
| L | 55 Cauchy matrices and 220 inverse-diagonal identities; 2,560 joint label cases; six tail-constant cases; 1,200 original-face incidence and 1,200 original-link field checks. | 960 derivative, 2,880 finite-shift and 960 difference comparisons on 960 Haar reference quaternion samples; 24 complete polynomial thermal/MGF matrices; 105 complete retained-window matrices on five actual four-edge physical graphs. |
| EX | Six rational exterior/source cases; actual triple projector and source Gram; eight CP bridge rows; all 63 nonempty permutation support subsets; 48 actual assignment matrices; four PSD trace controls and four binary affinity identities. | Four 60-digit Gaussian quadratures and six continuous SU(2) Haar controls; finite NumPy eigenvalue/singular-value checks. |
| IC | 36,773 exact algebra/geometry assertions, including 12 rational complete charged-face ratio bounds, nine exact six-fundamental simultaneous operator-Schmidt-rank checks, and original spatial torus incidence. | 159 separately tagged 70-digit Bessel/Fenchel/entropy evaluations. |
| T | 446 exact finite Casimir, insertion, Racah and covariance/Mehler checks. | 754 Bessel/joint-power and actual square/shared-link physical graph cases. |

Counts are neither independent theorems nor ETD events. They are not
independent Wilson Gibbs configurations. The programs' actual complete
JSON outputs are in [replay/](replay/) and are preserved without editing.

The extra 637 exact Cauchy assertions in IC's scoped L2/L4/L5 review were
executed by that review task and saved separately; they are not silently
added to the four main replay programs' counts.

## Analytic proofs versus numerical truncations

Theorems EX1/EX4, T4/T5 and IC4 address complete operators analytically.
The finite spectral matrices in the numerical programs are diagnostics
of those proofs; they are not interval certificates for omitted modes.
IC4's twelve rational ratio values certify evaluations of its proved
infinite-operator min–max bound, not a four-dimensional physical spectrum.

L's moderate-beta cap estimates often clip at one. Both the actual
floating matrix values and that vacuous analytic upper bound are
reported. Large-beta log-domain evaluations are evaluations of the
formula, not measurements of physical confinement.

The inherited finite theta/figure-eight interval or rational certificates
are credited at their original scope. Their code is not replayed here.

## Failures and corrections

[REVIEW.md](REVIEW.md) records the IC5 radical-bound direction repair,
the initial signed SO(3) triangle rank defect retained in
[the failed stderr](signed_transport/checks.attempt1.stderr.log),
and the squared-norm/parameter clarifications in the physical adapter.
The final checker preserves the failed control as a regression and
does not loosen a tolerance. Incoming ETD36-LER and ETD37 are preserved
with zero replay/event credit.

## Not performed

No external independent-model or human audit, Lean kernel validation,
interval-certified target-lattice physical spectrum, or full interacting
four-dimensional Wilson Gibbs simulation was performed. The actual
refinement-uniform source-variance or signed spatial residual bound
remains OPEN. All new analytic claims are PROVED-DRAFT.
