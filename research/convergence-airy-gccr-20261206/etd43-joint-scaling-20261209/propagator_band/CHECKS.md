# Execution record

Executed from this folder:

```bash
OPENBLAS_NUM_THREADS=1 python check_propagator_band.py > checks.log 2> checks.stderr
```

Observed exit code zero and empty stderr. Output reports:

- 3,569 exact Fraction assertion groups for coefficients, Boolean
  identities, the actual-model negative-minor multiplier and mixed
  commutator algebra.
- 2,768 floating Fejer/finite-shift checks.
- 36 actual continuous SU(2) one-face operator cases, beta=16,64,256,1024,
  powers t=1,2,64 and three widths. Magnetic integrals use the exact Bessel
  formula before the stated representation cutoff. The maximum displayed
  floating tail upper-bound evaluation is about 3.086e-34. The Bessel
  values, eigenvalues, errors and tails are not outward-rounded intervals.

The negative coefficient minor is exactly `-2225/11664`. Analytic
congruence by three nonzero actual Perron coefficients gives the actual
stationary-block nonpositivity; this does not depend on an eigensolver.
The additional determinant numbers are diagnostics of that implication.

The random coefficient factors are deterministic synthetic algebra
controls, not Wilson samples. The one-face matrix retains the complete
physical class space before its explicit cutoff; it is not a four-
dimensional lattice or a calculation of its physical mass gap.

No assertion count is an ETD cycle count. No exact interval spectrum,
external model/human audit, Lean kernel run, or full Wilson Gibbs sampling
is claimed. The analytic proof, not the finite checks, supports the
unbounded-charge and arbitrary-volume norm statements.
