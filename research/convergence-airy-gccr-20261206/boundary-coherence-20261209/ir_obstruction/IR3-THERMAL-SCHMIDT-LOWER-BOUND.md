# IR3 — Actual thermal boundary charges force a smooth Schmidt-rank cost

2026-12-09. **PROVED-DRAFT conditional on ETD39's stated full-window thermal
charge theorem.** This is a necessary approximation cost, not a physical gap.

**Late incoming duplicate: ZERO NEW EVENT CREDIT.** After this parallel draft
was written, the complete incoming ETD40-BDR file at
`d40e0478e61623c76158b1da538c68f610002103` was read. Its R1 already proves
this same original-link retained-weight obstruction. Its R2 is stronger:
on growing two-plane cuts, it raises the necessary raw rank exponent from
one-half to one per switching vertex using a joint orbit uncertainty bound.
This note is retained as a same-team parallel derivation check, not as a new
result or an independent external audit. See
[ETD40-BDR at its pinned incoming commit](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d40e0478e61623c76158b1da538c68f610002103/research/convergence-airy-gccr-20261206/ETD40-BDR-JOINT-BOUNDARY-RANK-DRESSED-TRIAL.md).

## New obstacle and original source

Retaining thermal charges and their phases still leaves the possibility of
compressing the joint trial into a very small Schmidt-rank subspace across the
ORIGINAL spatial link partition. Entropy alone would not settle a fixed-error
approximation question, because an arbitrarily small tail can carry large
entropy. We therefore prove a direct retained-Schmidt-weight bound.

Read Donnelly, *Decomposition of entanglement entropy in lattice gauge theory*,
arXiv:1109.0036v2, §II equations (14)–(32), including the Schur-lemma proof.
The representation/multiplicity separation is adapted here to an ORIGINAL-edge
partition and ETD39's partial-gauge FUSION charges. No new boundary links or
artificial edge-state extension are added. The Schur algebra is inherited
standard mathematics; the recomputed return is its quantitative full-window
approximation obstruction using the actual thermal charge law. The incoming
duplicate now owns the event credit for that return.

## Exact decomposition in the actual Hilbert space

Split the original links into `L,R`, and impose interior Gauss constraints
inside each side. The complete physical Hilbert space is a subspace of
`H_L tensor H_R`. At the mixed vertices `V_boundary`, partial gauge actions
on the two sides are mutually dual. Compact-group representation decomposition
gives

\[
\mathcal H_L=\bigoplus_{\mathbf m}
V_{\mathbf m}\otimes\mathcal M_{L,\mathbf m},\qquad
\mathcal H_R=\bigoplus_{\mathbf m}
V_{\mathbf m}^*\otimes\mathcal M_{R,\mathbf m},
\]

where only allowed labels occur and

\[
d_{\mathbf m}=\dim V_{\mathbf m}
=\prod_{x\in V_\partial}(m_x+1).
\]

The joint Gauss singlet in `V_m tensor V_m*` is the normalized maximally
entangled vector. Thus every normalized physical vector has the exact form

\[
\psi=\bigoplus_{\mathbf m}
\sqrt{p_{\mathbf m}}\,|\mathrm{Singlet}_{\mathbf m}\rangle
\otimes\varphi_{\mathbf m},\quad
\|\varphi_{\mathbf m}\|=1,\quad\sum p_{\mathbf m}=1.
\]

After tracing the right side,

\[
\boxed{
\rho_L=\bigoplus_{\mathbf m}
p_{\mathbf m}{I_{d_{\mathbf m}}\over d_{\mathbf m}}
\otimes\rho_{L,\mathbf m}.
}                                                        \tag{1}
\]

For completeness, invariance of `psi` under the diagonal boundary gauge group
implies that `rho_L` commutes with its left representation. Schur's lemma makes
it scalar on each irreducible factor. Taking each block's trace fixes the
scalar `p_m/d_m`; no condition is imposed on its multiplicity state. Distinct
joint irreducible labels are orthogonal. This proves (1), also with infinite
multiplicities by finite-rank approximation and trace-class convergence.

## Actual complete-window occupation

Keep IR1's original untwisted, unpinned dyadic-torus contract. Let
`psi in Ran F_theta` be any unit vector. Choose `s` mixed vertices with actual
crossing faces. For each fixed `theta>0, eps in (0,1)`, ETD39-R2/R3 gives a
`c=c(theta,eps)>0` and a volume-independent large-beta threshold such that

\[
\Pr_\psi\{m_x\ge c\sqrt\beta\}\ge1-\varepsilon
\qquad(x\text{ among the }s\text{ chosen vertices}).       \tag{2}
\]

The statement covers every vector and every superposition in the complete
window. There is no independence between vertices. For
`delta in (eps,1)`, Markov's inequality applied to the number of bad vertices
shows that, with probability at least `1-eps/delta`, at least

\[
k=\lfloor(1-\delta)s\rfloor
\]

vertices satisfy the lower bound. Set `h=max(1,c sqrt(beta))`; take beta large
enough that `c sqrt(beta)>=1`. On this good joint-charge event,

\[
d_{\mathbf m}\ge h^k=:D_{\rm good}.                     \tag{3}
\]

## Fixed-error Schmidt-rank obstruction

For EVERY normalized vector `v` of Schmidt rank at most `R` in the original
`H_L tensor H_R`,

\[
\boxed{
|\langle v,\psi\rangle|^2
\le \min\left\{1,{\varepsilon\over\delta}
                  +{R\over(c\sqrt\beta)^k}\right\}.
}                                                        \tag{4}
\]

Proof. Split (1) into positive good and bad blocks. The bad part has trace at
most `eps/delta`. Since every `rho_L,m` has trace one and norm at most one,
the good part has operator norm at most `1/D_good`. Every rank-R projector
therefore captures at most `eps/delta+R/D_good` of `rho_L`. The largest possible
squared overlap with a Schmidt-rank-R vector is the sum of the largest R
Schmidt weights, equivalently the maximal rank-R projector expectation in
`rho_L`. This proves (4) without using an entropy-to-rank approximation.

The inequality is uniform over `psi in Ran F_theta`, so also

\[
\boxed{
\|F_\theta v\|^2
\le\min\left\{1,{\varepsilon\over\delta}
                  +{R\over(c\sqrt\beta)^k}\right\}.
}                                                        \tag{5}
\]

Consequently, an approximation capturing squared overlap at least `1-zeta`
must have

\[
R\ge\left(1-\zeta-{\varepsilon\over\delta}\right)_+
\cdot(c\sqrt\beta)^k.                                   \tag{6}
\]

For any unit rank-R trial in `H_L tensor H_R`, extend `G` by zero on the
orthogonal complement of the physical space. Spectral splitting gives
the direct Rayleigh limit

\[
{\langle v,Gv\rangle\over\lambda_0}
\le\theta+(1-\theta)
\min\left\{1,{\varepsilon\over\delta}
                  +{R\over(c\sqrt\beta)^k}\right\}.       \tag{7}
\]

If a trial is first Gauss projected and then renormalized, this statement
applies to that resulting vector only after checking its Schmidt rank.
Gauss projection is not assumed to preserve the original rank.

Thus thermal charge support places an exponential-in-boundary-size lower
cost on an ordinary Schmidt expansion. A tensor network may encode this
with multiple local bonds; (6) constrains the product of crossing bond
dimensions, not each individual implementation or its runtime.

## Entropy consequence and limits

From (1), the von Neumann entropy, allowed to be infinite, obeys

\[
S(\rho_L)\ge\sum_{x\in V_\partial}\mathbb E_\psi\log(m_x+1)
\ge s(1-\varepsilon)\log(c\sqrt\beta).                  \tag{8}
\]

This direct consequence has ZERO extra event credit. It is specifically a
non-Abelian representation-dimension cost: the same factor is one for U(1).
It is nevertheless kinematic Gauss entanglement combined with a local actual
occupation estimate, not evidence of infrared mass generation. It does not
replace control of the multiplicity states or relative inter-charge phases.

The root's explicit single-square heat-character trial has a sharper exact
Schmidt spectrum and a `beta^(3/2)` fixed-fidelity rank scale. That is a
constructed finite graph state; (4)–(7) concern every state in the target
model's full low window under the inherited assumptions. They are distinct
claims. None of these ranks is the operator Schmidt rank or the number of
physical low eigenstates.
