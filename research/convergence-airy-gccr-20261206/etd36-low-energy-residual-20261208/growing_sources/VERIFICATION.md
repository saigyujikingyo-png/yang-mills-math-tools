# Verification and exact scope

The final complete execution of `python checks.py` exited0 and wrote
`checks.json` plus `execution.log`. The script records its own SHA256,
runtime versions and fixed seed20261209. This is a deterministic finite
check suite plus ordinary quadrature, not a full-model Wilson simulation.

## Exact checks

- 16 SymPy rational/complex identities clear the exact stereographic
 denominator at degrees1–4; the resulting polynomial degree bound2L
 and the unit sphere identity are also verified.
- 2040 Fraction cases check the actual weighted coupling coefficients,
 including kappa=1 and small positive kappas, drift176/27<7 and both
 thermal-cap/exterior regions. These test the displayed algebra, not
 the exponentially small numerical value of kappa_L.

## Original geometry and continuous Haar evidence

The full4^4 periodic lattice contains1536 original plaquettes. Twelve
continuous SU2 private-link pairs verify the original eleven-face
conditional action, two winding-loop half traces, and the flat noncentral
toron exterior. Three independent full local gauge changes verify gauge
invariance. Maximum action discrepancy was3.55e-15; maximum gauge
discrepancy was1.11e-15. These are floating quaternion checks, not exact
rational claims and not independent Wilson Gibbs draws.

Six original Haar monomial integrals analytically integrate the four
nonselected angular variables and use generalized Laguerre quadrature for
the two selected magnitudes. The original source and its exact finite-beta
normalizer remain. The largest recorded two-resolution log-odds difference
was7.64e-8 after the low-degree resolution correction. At beta=1,000,000,
L=64, the opposite-sign probability was about1.66949e-19, with normalized
thermal gradient per L about5.03602 and KL per L about1.99882. Values
close to one are represented by their small sign-error probability or
log odds, not by subtracting an unresolvable number from floating one.

Twelve continuous vMF source moments include complex amplitudes, radial
cancellations and near-zero sections. Four paired-row overlap diagnostics
use the actual changed fields and conditional normalizers. The analytic
overlap lower bound is stored only logarithmically; exp[-1200(L+1)] would
underflow, so no floating nonzero-reserve certificate is asserted.

Six Hermite rows, degrees4–48, diagnose Gaussian H1 polynomial completion.
The degree48 row has sign correlation about0.999693, thermal gradient
about9.25331 and KL about2.06297. The actual finite-beta Wilson diagonal
transfer is proved analytically in GS4 and is not mislabeled as numerical
evidence from these Gaussian rows.

Four rational-source integrals use the full original Haar reduction,
positive/negative quadrants split analytically and endpoint-weighted
Jacobi quadrature. The two-resolution discrepancies are below1e-13.
At beta=2 and epsilon=0.003 the sign correlation is about0.907335.
The analytic epsilon→0 theorem is established by the exact local
coordinate argument, not extrapolated from those four points.

Finally160 positive finite joint-law comparisons test the full
conditional-norm measure comparison numerically by singular values.
These are finite algebra regressions, not substitutes for Wilson data.

## Development history and review

The original failure trace and subsequent check corrections are retained
in `initial-quadrature-resolution-failure.log` and
`DEVELOPMENT-FAILURES.md`. No failures are counted as new mathematical
events. Root's cold audit of GS2/GS3 is recorded in SOURCES.md. No external
independent model, human expert, Lean proof, interval arithmetic or
complete interacting Gibbs sampler was used. Every theorem remains
PROVED-DRAFT under its displayed source and exterior contract.
