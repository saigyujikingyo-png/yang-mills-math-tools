# Integration review and evidence scope

2026-12-06. Root integration on top of the shared research branch. Reviews
were performed as separate internal mathematical tasks with the available
models; no outside Fable, Neon, Google or Anthropic session was dispatched.
No claim of external peer review or Lean replay is made.

## NDW

The `neon4_cb01` task independently reviewed the root derivation; its full
artifact is [NEUTRAL-DOUBLE-WINDING-REVIEW.md](NEUTRAL-DOUBLE-WINDING-REVIEW.md).
It found a real first-draft gap: a base support with only even time winding
can lift to nonzero winding on the double cover. The repaired proof uses the
stronger fact that below the degree threshold, **all nonzero integer winding**
is excluded by the same temporal-face budget. The corrected theorem, the
twelve-face coefficient, and the anisotropic complex-zero countercontrol
passed that review. The proof preserves the repair as a regression note.

Root also checked the three-torus Haar contractions and the full-period
cover temporal cocycle. The eight lift surfaces are explicitly products
`S1 x C6`, so their orientability/genus does not rest on a floating diagnostic.

## Affine character transfer

Root read the complete derivation and checked affine normalization, the
signed partial permutation, the variance identity, conditional phase pairing,
reflected trace normalization, and the counterexamples. The `neon4_surgery`
task independently checked AC13, AC-3 and the rare-mode example; see
[AFFINE-TRANSFER-REVIEW.md](AFFINE-TRANSFER-REVIEW.md).

Small corrections are in the integrated proof: `A+(0,v)` translates the
**input/right** boundary under the stated operator convention; the common
even-trace integral must be positive and finite; the strict-positive
denominator counterexample uses `0<epsilon<1/2`; uniform probability measure
does not change the ordinary operator trace `Tr I=2^d`; and the rare odd mode
includes its `sqrt(D_-)` normalization. The closed comparison remains
conditional on actual matched reflected sewing.

## Collective frame exchange

The frame task derived CE1–CE11. Root independently checked the complete
analytic chain: the simple involution `(-w,v,-u)`, the constrained angular
minimum, the optimized involution, nonnegative-coupling norm formula, closing
cost `||L H^T L-H||`, and the mixed derivative in CE6. In CE6 the radial
anisotropic covariance contribution cancels because
`a·(Hc+H^T a)=0` when `c=-a`, leaving the displayed positive coefficient.

Root also checked the 25-beta-eta field perturbation price per leaf, the
100-beta-eta log-ratio bound, the Haar cap lower bound, and the finite-energy
normalization. The exact geometry supplies 38 retained links and 140 touched
faces; that count is not assumed for arbitrary tube geometries. An additional
independent task checked CE3–CE5 before integration, including the necessary
`J_L J_R>=0` restriction.

The actual local double-face flip is not identified with a magnetic tube
twist. The one-face counterexample and the full multilinear cost remain in
the statement. CE9 is not a beta-uniform typicality theorem. CE10/CE11 remain
conditional on a correct whole-tube map and actual joint good-event input.

## Finite affine entropy

Root independently rederived FE1 and FE4 from relative entropy. Exact affine
feasibility removes the row-space term. The Gibbs variational identity gives
the residual log-moment bound; integrating tilted variance at most
`osc(r)^2/4` gives `osc(r)^2/8`. The rational logarithm series, negative
power-of-two interval reversal, and feasibility rejection in the supplied
code were inspected and replayed.

This upgrades the finite FE derivation from author draft to internal
**REVIEWED** status. The explicit examples are **EXACT-FINITE-CERTIFICATE**.
The weighted free-energy identity is proved analytically; the executable
currently certifies the entropy specialization. Applicability to actual
Wilson weights and constraints remains **CONDITIONAL**. Same marginals
alone do not control the center parity or an entire correlation matrix.

## Concurrent 6.2 slab card

The branch advanced during integration through `a6ec423`. Root read the full
new SF draft and checked the identities; the frame task independently reviewed
SF1–SF4 and the SF5 implication. See
[SLAB-FRAME-INDEPENDENT-REVIEW.md](SLAB-FRAME-INDEPENDENT-REVIEW.md).
The full original Wilson magnetic marking in SF1 is valid and supplies an
interface the local CE construction did not claim. The finite Jensen,
cooperative frame, polar and winding statements passed the directed review.

One sentence requires an explicit qualification: other holonomies merely
commuting with a trace-zero P3 do not ensure a single-sided frame. The review
states the common signed-holonomy eigenvector condition for **all** based
closed paths, including contractible loops for a nonflat connection, and
retains the `P1=P3=i sigma3` counterexample. The original concurrent file is
preserved; promotion here uses that precise condition. No author diagnostic
script was rerun, and no physical-scale distributional input was supplied.

Before publication a further concurrent update arrived through `05f5845`:
CB-Z2/ETD-05, source-navigation additions and the offline-handoff rule. Those
commits were fast-forwarded and preserved. Root read CB-Z2; it remains at
its author's stated evidence scope, including the conditional status of
the recent external characteristic-two theorem. No separate full independent
review or additional CB-Z2 execution is asserted by this packet.

## Executed checks and stopping point

Four integrated programs were run with Python `-I -B`, without `-O`. Each
saved result matched its author record. `REPLAY.json` preserves commands,
script/output hashes and exit status. Assertions and mathematical proofs
are distinct: finite enumeration supports the stated algebra, and random
floating frame checks support implementation consistency, not an interacting
Wilson distributional estimate.

No production Monte Carlo, upstream AlphaEvolve full certificate, author
Lean project, or local Lean kernel was replayed. No new physical coarse-scale
measure estimate, dense-vacuum matching, spatial extension, or continuum
mass-gap result is claimed.
