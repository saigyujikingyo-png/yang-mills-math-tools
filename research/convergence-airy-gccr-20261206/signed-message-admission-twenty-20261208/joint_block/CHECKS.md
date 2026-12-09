# Executed checks for JB1–JB5

Run date: 2026-12-08. Deterministic seed: `2026120821`.
Command from the repository root:

```bash
python research/convergence-airy-gccr-20261206/signed-message-admission-twenty-20261208/joint_block/checks.py
```

The final run returned **PASS**, exit code 0, with empty final stderr.
Its complete machine-readable output is `CHECKS.json`; the execution
output is `checks.log`. The final runtime was about 9.85 seconds.
The program uses Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0,
mpmath 1.3.0, and SymPy 1.14.0.

## What was checked

| Object | Executed checks | Outcome and scope |
|---|---:|---|
| Original four-dimensional incidence | 8,448 original faces on three periodic lattices | Each elementary oriented block has one quartic and twenty linear affected faces; the full target-stack counts are `13M`, including `8M` mixed faces. Exact combinatorics. |
| Target-block packing | All 65,536 subsets of a 4 by 4 transverse torus | 743 independent sets; maximum size 8. The general matching proof is in the report. |
| Retained closed-surface pairing | 96 random cochains | The exact mod-two Stokes identity and target pairing agree. |
| Full original action versus block action | All 64 global twist sectors, 192 comparisons | Maximum floating absolute error `1.78e-15`; all affected faces retained. |
| Original periodic zero-Gram exteriors | Five holonomy angles, before and after a gauge transformation; 210 face evaluations | External fields have length `5 beta` while the loop holonomy varies. Maximum floating error `1.78e-15`. |
| Positive continuous Haar convolution | 15 cases | Positive radial/angular quadrature agrees with the independent 160-digit character expansion to maximum relative error `2.34e-14`. Includes a zero-field case. |
| Full flat Hessian | Exact symbolic matrices | Eigenvalues `(9,5,5,5)` and `(1,5,5,5)`; determinant ratio 9; SU(2) prefactor 27 and U(1) prefactor 3. |
| Flat center ratio | Six beta values from 4 through 128 | The exact positive-integral bound holds in every numerical check; scaled ratios approach the proved fixed-dimensional asymptotics. |
| Actual-to-flat action comparison | 3,200 deterministic parameter checks | No positive violation of the analytic comparison; 1,198 parameter sets meet `D <= 1/168`. These are not Gibbs samples. |
| Exponential bad-event coefficient | Exact rational arithmetic | `(1/32)(1/21)(1/168) = 1/112896`; `42/168 = 1/4`. |

The quadrature uses positive continuous Haar weights, with 90/140 radial
nodes and 32/48 angular nodes for refinement. It does not replace the
Wilson law by a Gaussian law. Character sums retain an analytic tail
bound; the bound is evaluated in high precision, without outward-rounded
interval arithmetic. Very small tails are serialized as decimal strings
to avoid false zeroes from conversion to binary64. A truly zero tail in
the zero-field case is recorded as zero.

At `beta = 128`, the computed SU(2) ratio is approximately
`1.65618e-110`; multiplication by `exp(2 beta)` gives `25.0319`, approaching
the proved limit 27. The U(1) scaled ratio is `2.96317`, approaching 3.
These finite values are diagnostics of the analytic proof, not estimates
of a physical mass gap.

## Preserved initial packaging failure

The first full run completed all mathematical assertions and failed only
when writing the result object: Python's JSON encoder rejected a NumPy
`int64` count. The complete traceback is preserved in `first-run.stderr`.
Converting that count to a Python `int` fixed serialization. A subsequent
formatting change preserved tiny tail bounds as decimal strings. The final
full replay passed. No mathematical assertion, tolerance, or sample set
was weakened in response to the packaging failure.

## Limits

The report contains the proofs; these checks support incidence,
orientation, constants, algebra, and numerical integration. They are not
interval-certified computations, Lean verification, an independent model
review, or a full interacting Wilson Gibbs run. The actual probability
theorem imports the precisely scoped ETD30B moment estimate; its
hypotheses are not independently validated by these diagnostics. Tests,
packaging fixes, and same-team reviews count as zero ETD cycles.
