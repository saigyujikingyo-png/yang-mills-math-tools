# Eight frozen program executions and their limits

The root runner executed five original programs, then retained that verified
record and executed three newly added scripts from byte-identical isolated copies. Every exit code was0; every stderr was empty; all parsed
success fields matched the programs' documented values. All eight isolated result files match the author result bytes exactly.
The individual comparisons are recorded explicitly in REPLAY.json. Script hashes before and after
execution agree. See [REPLAY.json](REPLAY.json) and the raw `replay/` outputs.

| Program | Exact finite evidence | Numerical evidence and scope |
| --- | --- | --- |
| [GI1–GI5](root/checks.py) | 33,792 original4D face incidences across three geometries; 96 Fraction quaternion/adjoint identities; exact counterexample to pointwise-implies-Loewner inference | 1,200 shared-axis tests; 90 finite positive-matrix full-source controls; deterministic connection heat/bracketing and massless Gaussian Green tests. These are not Wilson Gibbs samples. |
| [GI6](root/checks_gi6.py) | 65 Fraction character, Haar, parity and energy identities | Nine finite polynomial source energies using70-digit Bessel values; explicit lower-bound growth and the centered neutral spectator. High precision is not interval certification. |
| [SK](spatial_kinetic/checks.py) | Exact complete two-source trial Gram;392 S3 square-completion matrix entries;64 product kinetic inequalities | Ten original rectangular incidences,210 Gaussian integral tests,640 Bessel inequalities,320 commutator configurations and500 global-gradient controls. SK6's infinite-dimensional spectral convergence is analytic, not numerically certified by these checks. |
| [OP](orbit_physical/checks.py) | 685 Fraction polynomial/Hermite/centering identities | 1.28m auxiliary Bingham proposals;1,800 continuous flips;61,440 full original-face evaluations; whole uncentered/centered source Grams and independent quadratures. No full Wilson Gibbs run. |
| [NR](neutral_replica/checks.py) | 12 rational actual-pair quotient, source and complete-power controls, retaining diagonal atoms | 12 SU2 axis integrals,16 bridge-character integrals,36 Gaussian transported-source checks,8 U1 sector guards. No target4D interval spectrum. |
| [GI7](root/checks_gi7.py) | 296 rational SU2 coefficient/derivative identities and8 exact root-gauge covariance cases | 288 independently varied group finite differences and56 derivative/ridge inequalities. Maximum finite-difference relative error9.92e-11. These do not certify a Sobolev limit or a Gibbs law. |
| [SK7 review](spatial_kinetic/REVIEW-SK7-OP-CHECKS.py) | 98 Perron weighted-identity/cosh checks |20 radial increment comparisons and1000 continuous center-geometry cases. The analytic spectral theorem is not inferred from these finite controls. |
| [NR3-D](neutral_replica/check_depth.py) |27 rational divergence comparisons and32 correlated finite all-source controls |5 continuous SU2 class kernels at64/96 nodes and16 depth-threshold checks. The quadrature is not an interval/full-spectrum certificate. |

The OP centered source computation has maximum normalized centering residual
below9.4e−16, Gaussian-coordinate refinement change below2.5e−14 and independent
original-angle relative discrepancy below6.1e−13 in their tested regimes.
These are floating consistency diagnostics. Its explicit tails and growing-
degree asymptotics are paid in the analytic proofs, not inferred from residuals.

NR's Gaussian quadrature refinement difference is at most1.87e−8 in its stated
test set. The SU2 axis and bridge checks have absolute differences below
4.54e−14 and2.23e−16 respectively. No decimal is relabeled as exact because
it happens to be small.

## Initial runner error and correction

The first wrapper incorrectly required the JSON status literal `PASS` from
OP, whose documented success value is `ALL_CHECKS_PASSED`. The mathematical
program itself exited0. The wrapper was repaired to use that explicit
per-program status, then the complete runner was executed successfully.
[Repair record](REPLAY-RUNNER-REPAIR.md). No checker or mathematical tolerance
was changed. The final complete run resolves that concrete reporting failure;
no unrelated optional tests were added.

## Reproducibility and what was not run

The runner records Python/NumPy/SciPy/mpmath versions, one-thread numerical
settings, exact commands, elapsed times and hashes. The packet's root SHA256
manifest covers its published files and the Chinese main report; it excludes
itself to avoid a circular hash. Local stream manifests retain their original
scope. A separate publication receipt verifies Git blob identities against the
actual remote tree and preservation of the previous2240 blobs at the final proof baseline.

No external independent model/human audit, Lean verification, complete
interacting4D Gibbs simulation, growing-lattice physical interval spectrum or
independent historical ETD11 tail audit occurred. Analytic results are
PROVED-DRAFT, finite exact identities are EXACT-FINITE, and ordinary quadrature
or floating spectra are NUMERICAL-DIAGNOSTIC. The continuum mass gap is OPEN.
