# Same-team cold review of T1

Reviewer workstream: joint_cold. Date:2026-12-09. Count contribution:0.
Status: **no mathematical blocker found within the declared inherited
kinetic-tilt hypothesis**. This is same-team/same-model review, not an outside
independent audit or a new proof of the four-dimensional gap.

Read in full:

* `../T1-ACTUAL-TIME-BLOCK-COMPRESSION.md`, reviewed content SHA256
  `e8ab795fc63cae89dc90f11d9d12e2dba1897db6431e7e444960de340669bfbf`.
* ETD42 root/BW2-POSITIVE-COHERENCE-BAND.md, complete proof.
* ETD42 boundary_coherence/BW-COLD-REVIEW.md, moment/domain/phase averaging
  and multi-switch sections.

## 1. Unbounded partial-charge domains

The factorization

\[
C_x^kT^{s/2}=(C_x^kT^{1/2})T^{(s-1)/2},\qquad s\ge1,
\]

is valid and preserves the inherited norm bound. To make explicit why a
bounded extension pays the domain, approximate an arbitrary f by the dense
core f_j of the inherited product. Then `T^(1/2)f_j -> T^(1/2)f` and
`C_x^kT^(1/2)f_j -> Bf`, where B is the bounded extension. Closedness of
`C_x^k` gives `T^(1/2)f in Dom C_x^k` and the equality on all inputs.
Since `T^((s-1)/2)` is a contraction, the propagated moment bound follows.
No assertion for s<1 is justified by this argument; T1 correctly restricts s.

The three double-commutator terms are separately bounded by factoring
through `H_s^(1/2)`. In particular the middle positive form is
`(C_x H_s^(1/2))(C_x H_s^(1/2))*`. Finite spectral projections of C_x,
followed by strong convergence, justify the second-difference identity.
The first-commutator bound also proves norm continuity of the phase orbit,
so the Jackson integral is a genuine norm integral.

## 2. Several switches and compactness

For the explicitly commuting chosen partial-charge projectors, each phase
channel commutes with the other charge projections. It therefore preserves
bands already imposed at other vertices. Contractive telescoping has terms
`J_1...J_(i-1)(H_s-J_i(H_s))`; only the original H_s moment estimate is
needed. It does not require proving fresh moments for the intermediate
averages or independence of switches.

On a finite original spatial lattice, the original compact kinetic operator
and bounded magnetic factors make G compact. Functional calculus makes
T^s compact for s>0 because the scalar function vanishes at zero. Norm
continuity of the conjugation orbit makes each Jackson integral a norm
limit of finite sums of compact operators. Thus the compact min-max
argument is applicable after any finite set of switches.

## 3. Perron normalization and the complete second eigenvalue

Writing h=||tilde H_s||, contractivity and the norm error imply
`1-epsilon<=h<=1`. Min-max directly gives

\[
\lambda_1(H_s)\le\lambda_1(\widetilde H_s)+\varepsilon
=h\widetilde q_s+\varepsilon
\le\widetilde q_s+\varepsilon,
\]

and `qtilde_s <=(q_s+epsilon)/(1-epsilon)`. Both bounds are correct with
eigenvalues counted with multiplicity on the entire physical space. A
non-simple top eigenvalue would simply make the second eigenvalue equal
to one and prevent certification; no hidden simplicity assumption is needed.
The bound for the fully normalized operator difference is2epsilon, but the
one-sided eigenvalue estimate legitimately improves that particular cost
toepsilon through h<=1.

The subthermal lower conclusion is also valid under its additional stated
window assumptions: positivity sends `H_s<=T` to `Phi(H_s)<=Phi(T)`.
The lower norm estimate tends to one, and the upper norm is at most one
because the two operands are positive contractions. These extra assumptions
are not used in the upper comparison.

## 4. Remaining limitation

T1 first uses the entire actual block `G^N`. It does not estimate or
efficiently compute that block. Its band has infinitely many charge labels
and full multiplicities, and no complete nonvacuum margin has yet been
proved for it. The removal of the unnecessary microscopic clock factor is
a sound placement of a known positive approximation, conditional on the
actual inherited smoothing estimate, and is not a non-Abelian infrared
contraction theorem. No additional numerical checks were necessary for
this algebra/domain review.
