# Checks and verification scope

Date: 2026-12-08. Run from the isolated repository checkout:

```bash
python research/convergence-airy-gccr-20261206/actual-phase-occupation-twenty-20261208/phase_geometry/checks.py > research/convergence-airy-gccr-20261206/actual-phase-occupation-twenty-20261208/phase_geometry/checks.log 2>&1
```

Exit code: **0**. Machine-readable output: `checks.json`.
Runtime: Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0.
Seed for rational controls: 2026120857. The seed does not define a Gibbs
sample; it selects exact unit quaternions and finite joint-law examples.

## Exact geometry and original Wilson action

Five periodic four-dimensional lattices were enumerated, with w in
{1,2,3,6,8} and M in {1,2,4}. There are 79,872 original plaquettes across
these geometry cases. The 455 affected plaquettes have the claimed
incidence; the others contain no retained link. The checker verifies:

- All six original faces of each retained link are accounted for.
- Each two-variable face is exactly an internal temporal chain face.
- Interior side staples cancel and endpoint side staples cancel the
  additional outside temporal staple.
- The count is M(5w+6), including M(4w+6) one-variable faces.
- Forty exact rational quaternion configurations give equality between
  the complete affected Wilson action and the claimed chain action.
- The total interior side deficit is exactly 4M(w-1) for each example.
- Independent exact local gauge changes preserve each affected trace.

The construction uses full continuous SU(2) Haar variables in the proof;
rational quaternions are finite exact checks of its algebra, not a discrete
replacement for Haar integration.

## Exact bridge, sign and perturbation identities

Eighteen strictly positive rational endpoint/parity laws and positive
three-state phase controls were used. Enumeration covers 21,951 cycle
states for lengths 4, 6 and 8. These finite controls are separate from
the actual Wilson geometry and are not presented as Wilson samples.

The independent path-enumeration and matrix-power calculations verify
the normalized root and every actual stationary edge marginal, the
weighted edge domination, and the identity kappa=(A-J)/2. Every principal
minor of the finite signed coercivity remainder is checked exactly.

Twelve complete positive joint-law reweightings recompute both endpoint
marginals before building B and D. Rational checks verify the transition
comparison, B/D comparison, occupation perturbation and conditional-gap
variational comparison. The latter is verified by all principal minors,
with an exact known reference gap.

## Continuous diagnostics

Seven SU(2) Haar normalizer quadratures have maximum absolute discrepancy
1.11e-16. Six independent two-variable spherical convolution quadratures
have maximum absolute discrepancy 2.22e-15 against the corresponding
Wilson convolution series. The complete Fourier/Peter--Weyl tails have
separate analytic geometric envelopes; no fixed-order asymptotic is used
as an unproved all-spin estimate.

The w=beta/4 heat-limit diagnostics use beta=16,...,512. Their uniform
grid discrepancies decrease from 0.3847 to 0.01516, consistent with the
proved limit; the very small analytic series-tail bounds do not eliminate
floating-point error. Four projective-cap lower-bound evaluations are
positive. Four finite parameter sets meet PG4.10 and exhibit the contrast
between tiny four-cycle upper bounds and nonvanishing longer-cycle lower
bounds. They evaluate analytic inequalities, not occupation measurements.

## Counts and limitations

Total assertions: **6,796**, comprising 6,750 exact arithmetic/geometry
checks and 46 floating-point diagnostic checks. These counts add **zero**
ETD cycles. The numbered five-cycle count concerns obstacle/retrieval/
proof returns, not configurations, tests, constants, or reviews.

The root coordinator separately reconstructed PG1--PG5 and reported no
blocking error, specifically checking the two-bridge normalization,
length coefficient, actual-marginal perturbation, Riccati barrier and
reflection monotonicity. That is a same-team review. The sibling SP1/SP2
review in this directory is also same-team and counts zero.

No external independent-model verification, Lean validation, interval
certificate, interacting Wilson Gibbs sampling, U(1) numerical control,
global target-class matching, or continuum physical-spectrum conclusion
is claimed.
