# Executed verification and its limits

Date: 2026-12-09. Actual command, from this directory:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u checks.py > EXECUTION.log 2> EXECUTION.stderr
```

Exit code 0, `ALL CHECKS PASS`; stderr empty. Runtime and actual package
versions are in CHECKS.json. The recorded script was run once. No test repairs
or tolerance changes were needed. An earlier exploratory three-multiplier
commutator calculation also passed; it is not counted as another event.

## What was checked

- **117 exact finite identities:** squared half-trace path-spin matrix entries
  versus SymPy's exact Racah 6j formula. These check the continuous SU2
  recoupling used in the numerical model, not a finite-group replacement.
- **Three unaffected-interior commutators:** original W_U, W_V and relative
  W_UV^-1 multiplication commute with maximum floating error 5.55e-17.
- **Six actual continuous-group finite-cutoff spectra:** beta=1,4,16, two
  cutoffs each. The full admissible trivalent path basis is used, with all
  fusion labels under the stated cutoff. The matrix exponential retains the
  two original magnetic faces. Both the one-step and explicitly coupled
  trial are evaluated against the same Gram and Perron vector.
- **24 full-mode product evaluations:** L=1,2,4,8,16,32,64,128, each with a
  bounded, square-root and half-diameter depth. Every one of L^2 modes with
  its three color components enters. The bound in DV2 is tested against the
  complete finite products, including very small reserves.

The checks do not establish the analytical full operator limits; those are
inherited, read proofs in SC6/SK1/SK2. Nor does agreement of two numerical
cutoffs constitute an infinite-spin interval enclosure. The magnetic
matrix exponential is performed after cutoff in the numerical diagnostic,
and its outside excursions are not independently interval-bounded here.
DV1's all-tail theorem is analytic; the numerical values illustrate its
actual continuous-group realization at the listed beta.

The complete physical norm bounds in DV1/DV2 follow from proved true-Perron
overlap, the already paid complete spectrum and the positive compression
inequality, not from asserting that a trial residual or its cutoff is small.
No four-dimensional sampling, complete target spectrum or external audit
was executed. The script's runtime is not a research-event count.
