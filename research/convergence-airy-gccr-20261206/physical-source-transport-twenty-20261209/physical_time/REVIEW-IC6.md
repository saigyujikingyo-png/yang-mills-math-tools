# Scoped review of IC6: simultaneous laminar Wilson compression

2026-12-09. Reviewer: sibling agent `physical_time`, same model family.
Read IC6 in full and IC3's common-compression/rank-obligation argument,
using the already-read one-cut IC5 and ETD37 decomposition as an
explicit inherited input. This is an internal analytic review, not
an outside-model or human audit. It adds **zero ETD events**. The
author's new checker was being prepared; this review does not claim
an independent execution of it.

**Conclusion: no blocking defect found in the displayed analytic
construction.** The simultaneous rank result is limited to the
stated finite laminar family of original link subsets. The original
magnetic action and common Perron normalization are retained with
the displayed approximation error. No physical contraction follows
from the rank result alone.

## 1. Incompatible pair caps and raw-label support

Expanding every pair Casimir gives

\[
\sum_{i<j}(J_i+J_j)^2
=(r-2)\sum_iJ_i^2+\left(\sum_iJ_i\right)^2.
\]

On a Gauss singlet the last term vanishes. Pair spectral projections
may fail to commute with one another, but each commutes with the
original edge Casimirs. Their common range therefore decomposes
over the raw edge representation labels. In a nonzero common block,
each pair Casimir has the asserted upper expectation, while the sum
of edge Casimirs is a scalar. This proves the support inequality(3),
not merely its mean version. No commuting-pair assumption is needed
for this part. The four-fundamental singlet overlap supplies the
advertised physical-intertwiner noncommutation control.

This statement correctly says nothing about the actual source mass
discarded by imposing the caps. It also does not imply that every
laminar family leaves every original multiplicity unbounded: only
the multiplicity spaces surviving that family's chosen constraints
are retained without an additional truncation.

## 2. Strong commutation for the laminar family

For nested bundles `C subset D` at one vertex, write
`J_D=J_C+J_(D\C)`. The Casimir `J_C^2` commutes with all components
of `J_C` and with the disjoint remainder. It therefore commutes
with `J_D^2`. Disjoint bundles commute because they act on distinct
edge factors. At different vertices, left and right actions on a
shared original link commute.

IC6 explicitly justifies the passage from the formal commutators
to commuting spectral projections: fix all original Peter--Weyl
edge labels, work on the resulting finite-dimensional block, and
then take the orthogonal direct sum. This avoids an unjustified
strong-commutation assertion for unbounded generators.

Arbitrary cutoff functions of the charge tuple, including a joint
convex-cost sublevel set, consequently commute across the laminar
family. Each is invariant under the full vertex gauge group and
commutes with the kinetic product and electric center action. None
of this asserts commutation with the magnetic multiplier.

## 3. Complement identity on the Gauss range

For an ancestor D of a chosen cut C, put `X=J_D` and `Y=J_(D^c)`
at a fixed vertex. Their components commute across the two bundles,
and `(X+Y)psi=0` for a Gauss singlet. On each finite representation
block,

\[
X^2\psi=-\sum_a X_aY_a\psi
       =-\sum_aY_aX_a\psi=Y^2\psi.
\]

Both Casimirs preserve the Gauss range. Their restrictions there
are the same selfadjoint matrix, so their restricted functional
calculi coincide. The orthogonal direct sum extends this identity
to the charge spectral projections on the full Hilbert space.

The text correctly requires using the **same cutoff function and
original thresholds** on the complementary charge tuple. Recomputing
a cost with the complementary incidence counts would in general
select a different projection and invalidate the equality. IC6
explicitly excludes that mistake.

Since both original and complementary projections commute with
`P_G` and K, each ancestor replacement can be performed within the
kinetic middle `P_G K Q`. This does not replace a projection as an
unrestricted raw-space operator; it only uses its exact equality
on the Gauss range.

## 4. Locality and operator Schmidt rank at each cut

For a fixed C, proper descendants are supported in C, disjoint
members in its complement, and ancestor complements also in its
complement. The transformed local subsets remain laminar. In
particular, an original member disjoint from C is either contained
in a given ancestor D or disjoint from D; it cannot contain D
without containing C. Relative to `D^c` it is therefore disjoint
or nested. Ancestor complements are nested in reverse order.

Thus the products on each side are bounded commuting projections.
They can be moved through the other **kinetic/gauge/charge** factors
to obtain equation(5). The common middle operator remains the same
operator for all choices of C, although its side-factor expansion
is different for different cuts.

The one-cut singlet expansion of `P_G K Q_C` has at most
`sum_(q in I_C) prod_v(q_v+1)^2` terms, with unrestricted bulk
multiplicity operators inside its side factors. Multiplying this
expansion by a bounded operator supported in C and another supported
in `C^c` cannot increase its operator Schmidt rank. This proves
equation(6) simultaneously for the single common middle operator.
It does not assert a finite Hilbert-space rank or finite bulk
spectral dimension.

## 5. Magnetic multiplication is never commuted through a charge cutoff

The commuting projection union gives
`I-Q<=sum_C(I-Q_C)`. Sandwiching at the original feature position
proves positivity and the constant-one error bound(4). It also
gives `||A_F||<=lambda0(A)`.

The magnetic approximation is performed once on the **union** of
faces crossing any selected cut. Its combined relative error is
`eta=1-prod_p(1-epsilon_p)`. Since
`tilde A_F=D_M A_F D_M`, expanding this difference in its actual
operator order costs at most `2 eta lambda0(A)`. No form-order
claim for `D_M A_F D_M` relative to `A_F` is required.

For a fixed cut C, every unchanged exact magnetic factor is local
to a side: otherwise its face would belong to the union and would
have been approximated. A polynomial face in that union but not
crossing C is also local to a side. These local multipliers can be
absorbed into the corresponding left/right factors **while retaining
their order**. For example, multiplying a finite expansion
`sum_j X_j tensor Y_j` by local multipliers on its two ends gives
`sum_j (M_L X_j M_L') tensor (M_R Y_j M_R')`; this requires no
commutator to vanish.

Only faces actually crossing C contribute a rank cost there. Each
half polynomial has rank at most `d_(D_p)^2`, and the two halves
give the fourth power. Applying the same reasoning for every C
proves the simultaneous bound(8) for the same `tilde A_F`. The
union, rather than one cut's face list or a sum with duplicated
faces, is essential to this conclusion.

## Minor presentation notes and limits

The reviewed display(8) contained `d_{D_p}^{,4}`; the intended
exponent is4. This typographical issue was sent to the author.
The symbol `R_C` also denotes both a right-side projection in
section4 and a scalar rank bound in the following display; using
different symbols would make the proof easier to read. Neither
issue affects the underlying argument.

The theorem supplies a common one-step approximation with
simultaneous laminar spatial ranks and all-source relative error.
It does not preserve those ranks automatically after multiplying
the approximation by the exact half-time propagators, prove a
simultaneous theorem for arbitrary overlapping partitions, evaluate
the retained signed residual, or bound a physical nonvacuum ratio
uniformly under refinement. IC6 states those outstanding limits
explicitly. They must be preserved in the integrated report.
