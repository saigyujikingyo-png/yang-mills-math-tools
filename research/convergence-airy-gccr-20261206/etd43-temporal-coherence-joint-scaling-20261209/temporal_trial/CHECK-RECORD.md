# Executed checks and their evidentiary limits

2026-12-09. Main command, run in this directory:

```bash
python checks.py > checks.stdout.log 2> checks.stderr.log
```

Final run: exit 0, **PASS**, stderr 0 bytes. Complete machine-readable
output is [results.json](results.json); the concise summary is
[checks.stdout.log](checks.stdout.log). No Lean kernel or external model
was run. A numerical cutoff check is not an infinite-tail interval proof.

## Exact finite algebra

Sixty rational instances in dimensions one through five independently
construct the mixed bridge precision in the original variables (q, xi),
invert that matrix, and compare the resulting marginal and cross
covariances with the center-variable derivation. They also check the
full determinant normalizer, three-color Wick formula and response
inequality by exact SymPy rational arithmetic. The scalar excitation's
normalization and quadratic moment shift are checked exactly using
Gamma(3/2) moments. These are algebra checks supporting the analytic
derivation, not sixty separate research events or a formal theorem.

## Connected geometry and complete mode diagnostics

Nine filled-disk sizes L=1,2,3,4,8,16,32,64,128 check the original face
and boundary/interior edge formulas, sine normalization and uniform
pointwise bounds. Ninety-two deduplicated mixed probes retain all L²
spatial modes at L=1,2,4,8,16,32,64, using both boundary and adjacent
edge locations and parameter pairs (u,s)=(0,1),(1,0),(1,1),(4,3).
The complete normalizers, no-small-denominator bound and O((L+1)^−3)
response estimate pass. These floating mode computations do not
replace the uniform analytic estimates in TT2 sections 4–5.

## Actual continuous square: finite-beta floating diagnostics

The exact Haar character matrix is evaluated using modified Bessel
functions, diagonalized in a finite character compression, and its
eigenvectors are correctly transported from G to A before evaluating
the mixed probe. All four original kinetic factors are included.
The larger output space used for magnetic multiplication avoids
identifying the two Hilbert-space realizations incorrectly.

For u=s=1:

| beta | Complete-ratio approximation lambda1/lambda0 | Vacuum mixed expectation | First excited mixed expectation |
|---:|---:|---:|---:|
| 8 | 0.0334060918611 | 0.231693187589 | 0.0461272281629 |
| 32 | 0.0302657281791 | 0.223370517116 | 0.0429043040817 |
| 128 | 0.0296364585175 | 0.221428486337 | 0.0421436382213 |
| 512 | 0.0294865856688 | 0.220950802132 | 0.0419565775561 |
| Cold L=1 formula | 0.0294372515229 | 0.220792253511 | 0.0418945014482 |

At beta=32, increasing the character/output cutoff by a factor 1.25
changes the tested probe expectations by at most
1.2212453270876722e−15. This is a cutoff sensitivity diagnostic. The
omitted infinite representation tail and Bessel roundoff have not been
interval-enclosed, so these rows are **NUMERICAL-DIAGNOSTIC**, not
EXACT-FINITE-CERTIFICATE.

## TT1 phase completion and an implementation failure retained

Seven Laguerre coefficients were evaluated at 45 decimal working
precision. The j=1,...,6 weighted sum for N=1 is approximately
0.00625463279707195575930491250767; the analytically bounded spectral
remainder is at most r^14, approximately 1.9154940643128313e−11.
An independent two-dimensional kernel quadrature, with 120 and 180
Gauss–Legendre nodes on each axis over [0,6], gives respectively
0.006254632797937998 and 0.006254632797937727. Numerical integration
error is not an interval-certified part of these decimals.

The initial run failed inside mpmath's generic Laguerre hypergeometric
evaluation at remote infinite-interval quadrature points
(`ValueError: hypsum failed to converge`). The finite-degree Laguerre
polynomials were then evaluated with their exact three-term polynomial
recurrence. This changes the evaluation method, not the mathematical
formula. The complete final program was rerun successfully after that
repair. The final saved stderr is empty; this paragraph preserves the
failure and its actual fix rather than claiming every attempt passed.

## Verification scope

Root fully read TT2 and requested fixed-L embedding and uniform
parameter details, now explicit. The temporal agent's separate review
of NI is in REVIEW-NI.md. Neither review is independent external
verification. The inherited compact operator theorem is used as an
analytic input. No actual growing three-dimensional torus spectrum,
simultaneous physical refinement, or four-dimensional Gibbs sample
was computed.
