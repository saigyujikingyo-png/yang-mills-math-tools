# Physical-time verification and computational scope

Run from the repository root:

```sh
python -I -B research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/physical_time/checks.py
```

The script writes `checks.json`; stdout and stderr are captured in the
adjacent logs. It uses Python fractions and SymPy for exact identities,
mpmath at70 decimal digits for Bessel diagnostics, and NumPy/SciPy for
finite floating spectra. The program fixes BLAS threads to one.

## Checks actually performed

- 256 continuous Bessel cases at70-digit precision, including orders
  much greater than beta; both logarithmic barriers, T1.2 and T1.3.
- 128 exact rational Casimir-sum cases and480 complete joint-label
  power cases on up to256 links. The latter are floating diagnostics
  of T2, not a proof by a sampled grid.
- 56 exact rational noncommuting insertion expansions, with every
  occupied-slot pattern enumerated. They test T3.4's algebra without
  falsely commuting magnetic and kinetic factors.
- Six anisotropic continuous one-square transfer spectra at fixed
  time1, compared with the corresponding fixed-graph Hamiltonian.
  The measured errors decrease from about0.00508 to0.000162 as N grows
  from8 to256. The explicit analytic error is conservative and is
  often vacuous at small N; the raw values are retained in JSON.
- Seven isotropic one-square comparisons, beta4 through256, each
  at two representation cutoffs. These use exact continuous-character
  fusion formulas evaluated in floating point. The spectral ratios
  approach T4's exact `17-12 sqrt2`.
- 252 exact rational squared-6j values independently checked against
  SymPy, plus10 exact covariance/Mehler identities.
- Five connected seven-link two-face spectra, beta4,8,16,32,64, each
  at two cutoffs. The largest second cutoff contains12529 physical
  spin-network states. The observed beta64 ratio is about
  `0.043559485`, while the proved limit is
  `(23-5 sqrt21)/2 = 0.0435607626104...`. Convergence need not be
  monotone in beta. The largest absolute top-three eigenvalue change
  between the two cutoffs is about9.36e-10.

## The actual two-face matrix used in the diagnostic

States are `(n,m,l)` with `|n-m|<=l<=n+m`, n+m+l even, and n,m<=R;
every allowed l is retained. The exact kinetic diagonal is
`c_n^3 c_m^3 c_l`. The continuous physical magnetic multiplier
`cos A + cos B` is represented by its actual spin-network multiplication
matrix, not by independent faces. For `n'=n+-1,l'=l+-1`, multiplication
by `chi_1(A)=2 cos A` has coefficient

\[
 \sqrt{(n+1)(n'+1)(l+1)(l'+1)}
 \begin{Bmatrix}n/2&m/2&l/2\\l'/2&1/2&n'/2\end{Bmatrix}^{\!2}.
\]

The B-face formula swaps n,m. This follows by recoupling the fundamental
representation with n and tracing the old l projection: its scalar on
the new `(n',l')` summand is `(l+1)(n'+1)` times the squared6j symbol.
The two vertex factors and basis normalizations give the displayed
coefficient. The squared6j is computed by the exact rational Racah sum;
the square-root prefactor is floating.

With C_R this finite magnetic compression and K_R the true kinetic
diagonal, the diagnostic diagonalizes

\[
 K_R^{1/2}\exp[\beta(C_R-2I)]K_R^{1/2}
\]

using a sparse exponential action and Lanczos. This is a controlled
*numerical comparison of two cutoffs*, not a rigorous error enclosure
for compression of the exponential. The analytic all-spin T5 limit is
proved by the separate exact kernel and HS argument. No finite matrix
or cutoff-stability check is used as its premise.

## Evidence limits

No numerical entry is an interval certificate. No independent external
model or human audited these files. There was no Lean replay, no full
periodic4D Wilson transfer diagonalization and no Gibbs sampling. The
scope of each exact finite calculation is its displayed algebra. Root
may run the unchanged script in a fresh directory for a separate replay;
that is additional verification, not another ETD event.
