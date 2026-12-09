# Same-team cold review of PM4 and PM5

Reviewer: `joint_block`. Date: 2026-12-08. Count: **zero**.
Reviewed `../phase_message/REPORT.md`, PM4–PM5, the common operator
contract, and the associated exact matrix checks. This is a same-team
mathematical review, not an independent external model review or a
formal proof.

## Conclusion

No blocking mathematical defect was found in the displayed polar-energy
or completely positive propagation statements. The actual-law and
physical-source admission restrictions remain necessary. One wording
clarification was sent to the author: the stated source-frame covariance
uses **unitary** changes of frame (orthogonal changes for a real fiber)
in the fixed Hilbert metric. Arbitrary invertible changes require the
corresponding metric transformation. The author applied this clarification
before finalization; no mathematical or code change was needed.

## PM4: polar energy and cycle occupation

For the left polar factorization `R_yz = H_yz U_yz`, reverse orientation
gives `H_zy = U_yz* H_yz U_yz`. This relation and reversibility of `D`
make the two diagonal terms in the expanded edge energy agree after
integration. The cross term is precisely the quadratic form of `B`.
Consequently PM4.2 is an exact identity, including anisotropic `H`.

Each polar factor satisfies `0 <= H <= I`. For a cycle of length `L`,
the product of the minimum singular values is bounded by the minimum
singular value on every selected edge. Unitary telescoping contributes
one factor `L`; summing the `L` edges contributes the second. The
normalized two-bridge law has the required stationary edge marginals.
The resulting constant is exactly `1/(2 L^2)` in PM4.4.

For scalar messages, the holonomy defect is four on a negative cycle
and zero on a positive cycle. With `L = 2k`, the reserve reduces to
`kappa_(2k)/(2 k^2)`, as claimed. Rank deficiency makes the path amplitude
zero, so arbitrary unitary completion on null polar subspaces does not
create a spurious reserve. A pure unitary coordinate connection has
trivial cycle holonomy.

For an SO(3) rotation through angle `alpha` about `n`, the defect is
`4 sin(alpha/2)^2 (I - n n^T)`. Adding the two stated weighted occurrences
gives a minimum eigenvalue at least
`4 p sin(theta/2)^2 (1 - |n dot m|)`. A positive trace by itself leaves
the fixed-axis direction uncontrolled. This is a matrix occupation
criterion conditional on the actual bridge law, not a proof of its
occurrence under Wilson dynamics.

## PM5: positive propagation and exact control

The map `L(X)(y) = integral D(y,z) R(y,z) X(z) R(y,z)*` is completely
positive and subunital. Conditional matrix Jensen gives
`(Bf)(Bf)* <= L(ff*)`. Positivity iterates this inequality without
inverting any singular matrix. Reversibility of `D` and
`R_zy = R_yz*` make `L` selfadjoint for the integrated Hilbert–Schmidt
pairing. Taking the integrated trace therefore proves
`B^(2n) <= M_(L^n I)` and its displayed operator-norm consequence.
For an actual `B = T* T`, the bound controls `||T||^2`.

The loss formula `I - L^n(I) = sum_(j=0)^(n-1) L^j(I-L(I))` is an exact
telescoping identity of positive fields. The conditional mean matrices
must already be integrated before this map is formed, as the report
states.

The two-state finite example checks directly. The nontrivial symmetric
block of `B` is `[[3/4,1/4],[1/4,1/2]]`; its upper eigenvalue is
`(5 + sqrt(5))/8`. Its two-step propagated identity has maximum eigenvalue
`43/48`. The other diagonal entries in PM5.4 agree with exact rational
multiplication. Every crossing cycle contains a rank-one edge, whereas
staying cycles have identity polar holonomy. Thus the polar cycle reserve
vanishes while the two-step CP bound is strictly contracting. Rank-one
maps of the form `a b^T` and the stated diagonal maps lie in the convex
hull of SO(3), using two-rotation axis averages and left/right rotations.

This finite example establishes the algebraic distinction between the
two criteria. It is correctly not identified with a physical Wilson
sample or a proved physical-source embedding.
