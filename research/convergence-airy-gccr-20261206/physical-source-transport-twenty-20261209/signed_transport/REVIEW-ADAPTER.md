# Bounded internal review of the physical source adapter

2026-12-09. Reviewer: signed-transport task, same model/team.
Reviewed the complete root PHYSICAL-ADAPTER.md, the original-source
CONTRACT.md, and the displayed adaptive action and hypotheses in L5.
This is a **zero-event** composition review, not external peer review.
No checker was expanded or additional mathematical event claimed.

## 1. Haar wavefunctions and the actual stationary source law

At the stated finite lattice the strictly positive Perron vector permits
the exact unitary map

\[
\mathscr U:\psi\longmapsto f=\psi/\Omega,\qquad
\|\mathscr U\psi\|_{L^2(\pi)}^2=\|\psi\|_{L^2(dU)}^2,
\qquad \pi=\Omega^2dU.
\]

It intertwines A/λ0 with P and commutes with multiplication by every
original configuration event. Therefore spectral projectors and event
source norms are transported without a density comparison:

\[
\mathscr U E_\theta^{\rm Haar}\mathscr U^{-1}=E_\theta^\pi,\qquad
\|1_BE_\theta^{\rm Haar}\|^2=\|1_BE_\theta^\pi\|^2.
\]

Centering is orthogonality to Ω on Haar space, equivalently zero π mean.
The adapter does not confuse this with zero Haar mean. Its use of the
unknown actual Ω is an exact representation, not a numerical estimate or
a proof that a Perron-divided observable has uniformly controlled degree.
The input 0<θ≤1 is retained from the source contract.

## 2. Replica bad-event bound, including cross terms

The displayed Haar lift is correct. Every term has one copy of ψ and
vacuum factors Ω elsewhere, and Ω belongs to the spectral range
E_θ because its normalized eigenvalue is one. Thus the whole vector
lies in the tensor spectral range, with no assertion that its squared
source density is a product.

Write Π=E_θ^⊗r and let B_j be the event B in copy j. The multiplication
inequality and tensor operator bounds give

\[
0\leq \Pi\,1_{\cup_jB_j}\Pi
\leq\sum_j\Pi\,1_{B_j}\Pi
\leq r\eta\,\Pi.
\]

Consequently

\[
\boxed{\quad \|1_{\cup_jB_j}\Pi\|^2\leq r\eta.\quad}
\]

This covers every cross term in J_r f. It does not use independence of
interacting spatial regions or independence under the inserted source.
The precise quantity is the **squared** source norm, or source mass.
The unsquared operator norm is bounded by sqrt(rη); the original wording
“source norm at most rη” was flagged for clarification.

The arbitrary-source propagation bound is also correct:

\[
\|1_BP^N\|^2\leq\eta+\theta^{2N}.
\]

Use the two orthogonal input spectral components and Cauchy–Schwarz for
their output norm bounds. Applying the same tensor union argument gives
r(η+θ^(2N)) for the squared error of the complete product propagation.
Postcomposition with EX4's invariant projector is contractive, so the
bound also applies to its admitted replica channel. No division by a
possibly vanishing propagated-source norm is made.

## 3. The moving-observable Perron factor

Substitution of ψ=Ωf into L5.1 gives exactly

\[
\mathscr U\mathcal U_\Phi\mathscr U^{-1}f(U)
=\frac{M(U)\Omega(\Phi(U))}
       {M(\Phi(U))\Omega(U)}\,f(\Phi(U)).
\]

Both magnetic multipliers and both Perron factors have the correct
orientation. This is an algebraic substitution at the original
configuration; it is not a change of integration variable and introduces
no implicit Jacobian. The adaptive action retains L5's specified domain
and movement hypotheses. A physical gauge-invariant output additionally
requires the gauge-equivariance stated in L5. No claim of a bare
composition estimate follows after dropping the displayed factor.

## 4. A2 implies the complete physical acceptance bound

EX3 with the actual admitted physical slab gives A1. For centered f,
J_r is isometric and intertwines the slab with P^N, so its sum of
amplitude loss and endpoint source variance is exactly
||f||²−||P^Nf||². This covers neutral and charged physical directions.

Choose a uniform reserve 0<δ≤1. This harmless explicit range should be
stated: if the centered low-energy subspace is empty, A2 is vacuous and
an unrestricted δ>1 would make the written square root undefined.
Any stated positive reserve can be reduced to min(δ,1).

For the centered spectral split f=f_low+f_high, A2 yields

\[
\|P^Nf_{\rm low}\|^2\leq(1-\delta)\|f_{\rm low}\|^2.
\]

The high component has P spectrum below θ=e^(-aE_*), so

\[
\|P^Nf_{\rm high}\|^2\leq e^{-2aNE_*}\|f_{\rm high}\|^2.
\]

The two outputs remain orthogonal because the spectral projectors commute
with P. Adding the bounds therefore gives

\[
\|P^N|_{1^\perp}\|
\leq\max\{\sqrt{1-\delta},e^{-aNE_*}\}.
\]

Uniform δ>0, fixed E_*>0, and a positive lower bound on aN give the
stated uniform strict contraction. A computation on only finitely many
uncompleted sources would not prove A2. Spatial extension and continuum
matching remain additional obligations even after this finite-box gate.

## Finding

No substantive mathematical defect was found in the composition at the
stated hypotheses. Two text precision repairs were requested: use
“squared source norm” for rη, and explicitly cap δ at one. This review
does not establish the open quantitative A2 estimate, the inherited
source theorems beyond the displayed composition, or a physical mass gap.
