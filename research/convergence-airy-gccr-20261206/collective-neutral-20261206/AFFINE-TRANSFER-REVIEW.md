# Independent finite review: AC13, reflected trace, rare odd mode

2026-12-06. Reviewer: `/root/neon4_surgery`, independent of the affine-transfer author. Read `affine-next-work/AFFINE-CHARACTER-TRANSFER.md` and checked the original CB4.1 normalization in `CB4-AFFINE-BLOCK-PAIR.md`. This is a bounded mathematical review of the three requested nodes, not a replay of the author's scripts, a review of every lemma, or a Wilson-model identification.

Draft SHA-256 at review: `bce632af38168d47317c7afeaeb6024e39e21b301b79b35e26dd64cf54cb8337` (before the requested wording/scope edits).

**Verdict: PASS for the three finite mathematical claims, with the input/right-translation wording correction and two explicit scope guards below.** No replacement of the common skeleton law or missing counting/trace denominator was found.

## 1. AC13: phase pairing

With `(U_A f)(u)=E_v h_A(u,v)f(v)`, the translated relation `J(A)=A+(0,v_*)` changes the **input/right** boundary. A change of the input summation variable gives

\[
U_{J(A)}=U_A C_{v_*},\qquad U_{J(A)}P_-=-U_AP_-.
\]

Thus

\[
T_qP_- = \tfrac12\int U_AP_-\,(\pi_q-J_*\pi_q)(dA),
\qquad
\|T_qP_-\|\le\operatorname{TV}(\pi_q,J_*\pi_q).
\]

Here TV uses the usual probability convention, one half of the total variation measure. There is no missing factor two. Every `U_A` has norm at most one in the stated uniform L² space. The phase identity itself does not require center equivariance; center equivariance is needed later for multiplicative odd-subspace estimates.

Under mutual absolute continuity and the displayed uniform log-density-ratio bound, the pointwise inequality `|dπ−dJπ|≤tanh(ε/2)(dπ+dJπ)` proves the claimed TV bound. If the supports are not matched, the unmatched mass remains in TV; the finite log-ratio hypothesis cannot simply ignore it.

The rank factor in π is correct: the exact raw component `λ_q(dA) 1_A` has uniform mean `2^{-r(A)}λ_q(dA)`. Together with CB4's private-variable elimination this is precisely the `W 2^{-rank D_B-rank L_B}` weight. This is an actual conditional weight, not an unweighted relation count.

## 2. AC-3: reflected sewing and its denominator

For normalized counting measure on a group of size N, Walsh characters are orthonormal and the constant function has norm one. The Hilbert-space trace is the ordinary operator trace, not trace divided by N. If a kernel density h acts through uniform averaging, its matrix in the orthonormal point basis is `h(u,v)/N`; this is consistent with `Tr(I)=N`.

Assuming the actual representation `Z_m=∫ν c_sew Tr(S_q* S_q C^m)`, let `h_±=||S_qP_±||_HS²`. Since `S_q1=1`, `h_+≥1`. Positivity of kernel entries gives `Tr(S_q* S_q C)≥0`, and hence `0≤h_-≤h_+`. In particular, bistochasticity alone would not justify an even-trace lower bound for an unreflected S; the use of `S* S` is essential.

Direct subtraction and addition give

\[
Z_0-Z_1=2\int\nu c_{\rm sew}h_-,\qquad
Z_0+Z_1=2\int\nu c_{\rm sew}h_+.
\]

Therefore the weighting `Q(dq)∝ν(dq)c_sew(q)h_+(q)` and the expectation `b=E_Q[h_-/h_+]` are correct. All common block scalars remain in Q. They cannot be removed before averaging, and independently averaging each block's skeleton would change the object.

With each block center-equivariant, its odd restriction composes within the same odd space. Both the dimension bound `D_-∏ρ_j²` and the single-Hilbert–Schmidt-factor bound `η_j∏_{ℓ≠j}ρ_ℓ²` follow from standard operator/HS norm inequalities. The displayed `D_-=2^{d-1}` is necessary and has been retained.

**Scope guard:** for arbitrary positive ν and scalars, explicitly require
`0 < ∫ν(dq)c_sew(q)h_+(q) < ∞`.
Finite boundary dimension alone does not establish integrability of an arbitrary external skeleton measure. In a fixed finite Wilson partition this is normally supplied by its original finite integral, but it is an assumption of the abstract statement.

## 3. Rare collective odd mode

For the shear `M_a(u_0,u')=(u_0+a·u',u')`, an odd character `(1,γ')` is sent to `(1,γ'+a)`. Averaging over all a sends every odd character to the uniform average of all `D_-=2^{d-1}` odd characters. Therefore the odd matrix is exactly the orthogonal rank-one projection `P=11ᵀ/D_-`.

After adding reset weight ε, the odd operator and Gram matrix are

\[
T_-=(1-\varepsilon)P,\qquad
G_-=(1-\varepsilon)^2P.
\]

Every diagonal Gram entry is `(1−ε)²/D_-`, while the largest eigenvalue is `(1−ε)²`. In the uniform L² normalization, the surviving **unit** vector is

\[
f(u)=\sqrt{D_-}\,(-1)^{u_0}\mathbf1_{\{u'=0\}}.
\]

Its support has probability `1/D_-`. This precisely establishes the claimed rare-mode obstruction to diagonal-only character tests. It does not depend on an accidental change of L² measure. For `0<ε<1`, the reset makes the full kernel strictly positive while preserving center equivariance.

## Additional denominator countercontrol and boundaries of review

The §7.2 convolution example also checks directly: `Tr(T)=4π(0)=4ε`, `Tr(TC)=4π(v)=4ε²`, and the even trace tends to zero because of a negative even eigenvalue. Reflected sewing removes this cancellation. Give an explicit positivity range such as `0<ε<1/2`; the formula's third/fourth probability must remain positive.

No displayed claim reviewed here identifies uniform L² with the physical Wilson Perron space. The actual two-sided affine projection property, conditional phase balance, center equivariance, reflected gluing and physical-scale bounds remain required inputs. The current draft states these boundaries accurately. The input/output wording correction was already communicated to the author by the parent; this review independently confirms it.

**Replay status:** no new numerical or large enumeration tests were run in this review. Conclusions above follow from direct algebra. The author's listed counts and executable checks require their own replay record.
