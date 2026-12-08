# Execution record and evidence scope

Command, from this directory:

```sh
python checks.py > checks.log 2> checks.stderr
```

The initial SA1--SA2 script completed successfully. The extended
SA1--SA5 script also completed with exit code 0 and empty stderr.
`checks.json` and `checks.log` contain the final extended output. No
failed assertion was suppressed or tolerance widened in these runs.

## Exact finite checks

- 14,352 original four-dimensional face-incidence checks on four
  rectangular tori; all 100 private stars have six disjoint incident
  faces and all target faces are covered once. The geometries include
  odd third/fourth periods to test the stated parity scope.
- The six-edge ribbon boundary lies entirely in the retained links;
  its selected pivot is unmarked in all 64 twist sectors.
- Exact rational Haar degree-two cubature gives the signed bare-ribbon
  coefficient `1/16` at beta squared. The cubature integrates the
  required quadratic coordinate moments exactly; it is not a full
  nonlinear group integration surrogate.
- Six exact rational, complete center sums on a literal cubic patch,
  8,192 `(label, center)` states per case, agree with the source-current
  expansion. Activities include negative signs and nonzero other-label
  coefficients.
- Enumeration of all 65,536 face sets on a 4-by-4 coordinate torus
  gives minimum orders 16 (scalar), 14 (two-face compatible source),
  2 (bare target ribbon), 14 (separately labelled dressed ribbon).
  This is a coordinate-torus support check, not enumeration of the
  entire four-dimensional partition function.

## Floating diagnostics

- 24 original full-action decompositions: maximum absolute error
  `3.59e-13`.
- 6,000 generic/coherent/antipodal continuous star configurations:
  every norm inequality, score bound and Lipschitz bound passed.
  An additional 4,000 Bessel-ratio points cover `1e-9` to `1e8`.
- 12 independent one-dimensional continuous Haar quadratures:
  maximum scaled absolute error `4.45e-16`.
- 240 finite positive posterior laws: KL, harmonic/common overlap
  and signed-mean identities; maximum absolute error `1.07e-14`.
- 360 continuous ribbon configurations, including ordinary vertex
  gauge transformations and individual center flips: maximum trace
  error `8.89e-16`; 720 true-sign energy inequalities passed.
- 400 positive two-center-state fibers: exact-message formulas and
  generalized eigenvalues agree to maximum error `1.56e-15`.

Random quaternion draws in these diagnostics are reference/test
configurations, not Wilson Gibbs samples. Finite posterior laws test
algebra, not a replacement model for the original-law probability
theorems. Floating output is not interval arithmetic. The analytic
proofs, explicit assumptions and inherited energy theorem supply the
actual-law statements.

No new Lean replay, external independent model review, or complete
interacting Wilson sampling is claimed. A same-team root read checked
SA1--SA4 before SA5 completion; all such review and replay work counts
zero additional ETD cycles.
