# Executed verification and scope

Final freeze run: 2026-12-09. All six commands in README.md were actually run
after removing timing fields and after adding independent exact radial
integration. Every exit status was zero; all six stderr files are empty.

Runtime: Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0.
The numerical runs set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`.
No floating calculation participates in the certificate's acceptance.

## Exact algebra

| Check | Actual number | Result |
|---|---:|---|
| Independent radial Euler-beta integral entries | 140 | Exact norms and off-diagonal zeroes |
| Shared-right-Casimir polynomial identities | 140 | Exact polynomial zero |
| Complete Casimir characteristic polynomials | 49 | Exact allowed-spin eigenvalues |
| Independent 6j orthogonality and diagonalization blocks | 49 | Exact symbolic matrix identities |

These cover n,m<=6. They are checks of general analytic formulas, not a finite
enumeration proof for arbitrary representation labels. The interval program
at larger cutoffs evaluates the exact factorial 6j formula itself.

## Continuous floating diagnosis

Seven baseline points: beta=1,2,4,8,16,32,64. Three refinements: beta=4,16,64.
The largest baseline dimension is 70,210; the largest refinement is 102,510.
All conjugation-angle channels up to each (n,m) cutoff are included.

Across baseline and refinement runs:

- Largest computed eigensolver residual: 5.315e-17.
- Largest radial orthogonality error: 6.289e-13.
- Largest shared-Casimir eigenvalue error: 8.186e-12.
- Every charge-probability difference under the diagonal phase flip is zero
  in the recorded arithmetic.

| beta | Change in second/Perron ratio after refinement | Change in positive-loop trial Rayleigh fraction |
|---:|---:|---:|
| 4 | 2.082e-16 | 1.333e-15 |
| 16 | 1.860e-15 | 6.662e-16 |
| 64 | 2.312e-14 | 2.332e-15 |

These small changes are diagnostics and are not rigorous eigenvalue error
bars. In particular, extremely small phase-flipped values at beta=32/64 are
not resolved asymptotic measurements. The original low-beta phase comparisons
and the exact phase theorem are kept distinct.

## Three interval acceptances

| beta | R | rank | Number of exact 6j scalar entries | Certified full q upper value, rounded upward |
|---:|---:|---:|---:|---:|
| 4 | 6 | 140 | 336 | 0.062762388 |
| 8 | 8 | 285 | 825 | 0.059440290 |
| 16 | 12 | 819 | 3185 | 0.058242877 |

Each executed acceptance asserts `q < 1/10` using integer comparisons.
`certificate_beta*_R*.json` records exact rational bounds for m1,m2,m3,
Tr(G_R^2), the true trial Rayleigh lower bound, HS deflation norm, magnetic
remainder, complete omitted-spin tail and q. No claim rests on rounded
displayed decimals.

The positive kinetic-tail upper bounds, displayed diagnostically, are about
1.016e-9, 2.352e-8 and 1.946e-8 respectively. Those numbers are already
included in the certified q, not omitted as numerically negligible. The
trial Rayleigh lower bounds are about 0.0149133, 0.00856088 and 0.00669220 in
the normalized/shifted model convention stated in REPORT.md.

The three seeds are exact rational data. Regenerating their floating proposals
using `make_seeds.py` reproduced all stored coefficients; generation itself
has no interval claim. Early logarithmic-Gaussian seeds were superseded by the
positive outer-loop seeds, which changed the certified value without changing
the theorem or interval method. See CONCURRENT-INTAKE.md.

## Review and explicit limits

The parent performed a same-model cold review of the analytic G precision,
outer-loop covariance, positive all-spin tail, actual lifted trial, HS moment
identity, series tails and directed dyadic rounding. No error was found in
that review; timing-field removal and an expanded normalization proof were
requested and completed. This is internal review, not an external independent-
model audit. A parent replay can be saved separately without altering these
frozen source files.

There is no Lean verification. The certificate proves a finite-cell full
physical spectral assertion conditional on the explicitly supplied analytic
reduction; it does not prove a uniform four-dimensional physical mass gap.
No torus winding sectors exist on this filled cell, so the certificate cannot
be advertised as covering those sectors of the target torus.
