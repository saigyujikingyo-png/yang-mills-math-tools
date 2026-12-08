# H1 — Conditional Schur integration with a fixed holonomy

Date: 2026-12-08. Base supplied and reconciled by the coordinator:
`e3581554d0722292821d91de3c0fea03be494dde`.
Status: **PROVED-DRAFT**, with numerical controls recorded separately.
This is a compact-group reference calculation, not an identification of a
conditional Wilson band with the reference operator.

## Obstacle, retrieval and return

The ETD28 two-commutator theorem assumes independent Haar input for both
members of every pair. The ETD29 exterior fixes or strongly correlates physical
holonomies. Keeping both members Haar therefore has no paid original-law
justification. We first hold the second member completely fixed.

Primary return: Magee–Puder, *Surface Words are Determined by Word Measures on
Groups*, arXiv:1902.04873v2, Theorem 1.1 and Section 2, printed p. 6. The
actual PDF was reopened. Its operation is compact-group matrix-coefficient
orthogonality and convolution for disjoint independent letters. We stop the
Schur average after the first letter. The formula below is derived here;
the paper does not assert the physical conditional identification.

## Exact Fourier matrix and sharp odd norm

Fix any `Q in SU(2)`. Let `P` be probability Haar and let `mu_Q` be the law of
`C=[P,Q]=P Q P^-1 Q^-1`. For an irreducible unitary representation `rho_n` of
dimension n,

\[
\int\rho_n(C)\,d\mu_Q(C)
=\frac{\chi_n(Q)}n\rho_n(Q^{-1}).                 \tag{H1.1}
\]

Indeed the average of `rho_n(P) rho_n(Q) rho_n(P)^*` commutes with the whole
irreducible representation and has trace `chi_n(Q)`, so it is
`chi_n(Q) I/n`. No integration over Q is used.

Let `K_Q f(g)=int f(gC) dmu_Q(C)` on probability-Haar `L2(SU(2))` and
let the odd subspace consist of `f(-g)=-f(g)`. Write
`Q=cos(theta)+n sin(theta)`, `0<=theta<=pi`, and `a=|cos(theta)|`.
Peter–Weyl and (H1.1) give

\[
\|K_Q|_{\rm odd}\|
=\sup_{k\ge1}\frac{|\sin(2k\theta)|}{2k\sin\theta}
=a.                                                       \tag{H1.2}
\]

For noncentral Q, the upper bound follows from
`|sin(kx)|<=k|sin x|`, with `x=2theta`; the dimension-two representation
attains equality. At Q=+/-I the law is the point mass at I and the norm is 1,
consistent with the continuous interpretation of the formula.

Consequently a fixed exactly traceless Q kills every center-odd Haar-L2
direction in one such reference convolution. This requires neither a Haar
distribution for Q nor an average over its axis. It remains only a Haar-L2
operator assertion until the actual endpoint marginals have been matched.

## Exact zero-trace symmetry also survives arbitrary terminal weighting

When `Re Q=0`, choose any unit imaginary quaternion J perpendicular to Q.
Then `J Q J^-1=-Q`, and

\[
[P J,Q]=-[P,Q].                                           \tag{H1.3}
\]

Right translation of P by J preserves Haar, hence `mu_Q` is exactly invariant
under C -> -C. Thus, for every common nonnegative measurable terminal W with
finite nonzero pooled integral,

\[
\int W(C)d\mu_Q(C)=\int W(-C)d\mu_Q(C).                    \tag{H1.4}
\]

This includes a common retained exterior z if Q=Q(z) is traceless and P is
conditionally Haar under the stated reference disintegration. Class-dependent
source factors, a dependence of Q on P, and missing boundary weights are not
covered by that statement.

## New obstruction exposed

For `0<a<<1`, (H1.2) is small, but this does not provide a bound after arbitrary
common terminal reweighting. H2 shows that the two terminal measures are in
fact mutually singular for every nonzero a. Thus the zero-trace conclusion is
not uniformly stable in the source class used by ETD28 C7.

## Scope of existing public-method cards

We reuse, rather than claim a fresh dispatch of, the three-lab cards in
`etd28-signed-quotient-20261208/LITERATURE.md`: OAI-119-POSTERIOR for retaining
the true posterior law, ANTHROPIC-DAG for separating an algebra node from a
Wilson-law node, and GDM-DYADIC for requiring a genuine finite/tail-controlled
expansion. They are methodological provenance, not group-theory premises or
external reviews of this lemma.
