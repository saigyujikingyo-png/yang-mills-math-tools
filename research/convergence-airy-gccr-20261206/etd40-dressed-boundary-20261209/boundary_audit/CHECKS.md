# Check record and precise evidence boundary

Environment actually used: Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0. All random vectors use seed `20261209`. No network is needed to replay.

Final command, exit code 0:

```bash
OPENBLAS_NUM_THREADS=1 python research/convergence-airy-gccr-20261206/etd40-dressed-boundary-20261209/boundary_audit/checks.py > research/convergence-airy-gccr-20261206/etd40-dressed-boundary-20261209/boundary_audit/checks.log 2> research/convergence-airy-gccr-20261206/etd40-dressed-boundary-20261209/boundary_audit/checks.stderr.txt
```

## Exact finite algebra

The 25-by-25 SU(2) character matrix of the singular multiplier `(1-Re g)^(-1)` was integrated by integer Chebyshev recurrence and exact rational arcsine moments. All 625 entries equal `2(min(n,m)+1)`. The singularity is integrable with the genuine SU(2) Haar weight. This exact finite certificate supports the inverse-deficit mechanism; it is not a Wilson spectral certificate.

All angular indices `0<=ell<=n<=64` were checked as exact rational squared coefficients:

`a_(n,ell)^2 = ((n-ell+1)(n+ell+2))/(4(n+1)(n+2))`.

The 2,145 comparisons prove that the encoded finite rational coefficients agree and are at most `1/4`, with equality only at `ell=0`. The all-degree theorem is proved analytically in BA3, rather than inferred from the finite range.

## Floating continuous and algebra diagnostics

The normalized S^3 radial integrals were computed by continuous Gauss–Jacobi quadrature for all `0<=ell<=n<=10`, 66 pairs, including noncentral angular channels. Maximum absolute disagreement with the normalized raising coefficient was `9.536815781530095e-14`. Five finite complete angular-vector spaces check the signed complex quadratic factorization; maximum residual was `4.440892098500626e-16`. Neither calculation is interval arithmetic.

Four continuous SU(2) single-face models at beta 4,16,64,256 use the exact-in-form Haar character fusion coefficients. Each keeps `R=max(24,ceil(12 sqrt(beta)+10))`, all character degrees up to R, and the actual four-edge kinetic coefficients. The full Gram matrix is diagonalized in floating point. Both the vacuum and a complex superposition of two low modes are checked, so the operator projection and phase identities are not tested only on positive scalar amplitudes.

Checks include the BA1 low-charge-window overlap bound using the computed actual curvature norm; BA2's exact-in-core Schmidt spectrum, entropy and rank-fidelity bound; BA3's amplitude/alignment split, atom bound and slow-phase curvature estimate. The reported omitted positive A-spectrum bound is `c_(R+1)^4`, evaluated floating. At beta256 its ratio to the computed core top is about `1.22e-134`. This controls a positive omitted feature spectrum in exact arithmetic; floating quadrature/eigensolver errors and vector tail estimates are not interval-certified here. Therefore all single-face spectral/entropy numbers are **NUMERICAL-DIAGNOSTIC**.

The diagnostic uses a finite connected continuous-group graph, not the growing original four-dimensional lattice. There was no full Wilson Gibbs sampling, independent external audit, Lean kernel execution or physical continuum proof.

No failed final assertion is suppressed. An earlier BA1/BA2-only run passed before BA3 was added; the final run repeats it as a frozen combined replay, not another research event.
