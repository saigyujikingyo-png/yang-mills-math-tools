# EX4 — The standard replica representation retains the first physical mode

2026-12-09. **PROVED-DRAFT**. This is a physically admitted matrix
channel for the complete interacting finite Wilson transfer. The
representation is a permutation of full physical replicas, not an
assertion about the original magnetic category. Its contraction estimate
at fixed physical time is still **OPEN**.

## Obstacle and primary return

One might increase the number of replicas in EX1 and keep alternating
signs. That can remove the very first physical mode one wants to test.
The repair uses the standard representation of the replica permutation
group. Kowalski's *Representation theory* notes (version 2011-09-23),
§4.3.1, Proposition 4.3.1 and its complete proof, give the invariant
projection obtained by averaging a unitary representation of a finite
group. The construction below combines that exact projector with the
actual Wilson transfer and proves its physical norm and source admission.

## 1. Why the alternating r-replica test is insufficient for r≥3

Keep EX1's actual Doob transfer `P_N`, eigenvalues `ρ_j^N`, stationary
probability `π`, and complete physical sectors. On the alternating
`r`-tensor space, `P_N^⊗r` has eigenvalues

\[
(\rho_{i_1}\cdots\rho_{i_r})^N,
\qquad i_1<\cdots<i_r.
\]

Hence, when there are at least `r` nonzero modes,

\[
\|\Lambda^r P_N\|=(\rho_1\cdots\rho_{r-1})^N.
\tag{1}
\]

For `r=2` this is `ρ1^N`; for larger `r` it need not determine `ρ1`.
For example the strictly positive two-state transition
`P=(1−δ)I+δΠ`, with any positive stationary `π`, has eigenvalues
`1,1−δ`. Its third exterior power is exactly zero, while its first
nonvacuum eigenvalue tends to one as `δ↓0`. Thus vanishing of a
three-replica determinant can coexist with an arbitrarily small gap.
This is a spectrum-matching failure, not a claim that Wilson theory has
only two modes.

## 2. True permutation posterior and its source fiber

For `r≥2` let

\[
V_r=\{v\in\mathbb R^r:\sum_i v_i=0\},\qquad
v_j=e_j-\frac1r\mathbf1.
\]

Let `D_σ` denote the orthogonal restriction to `V_r` of the permutation
matrix with `D_σe_j=e_(σ(j))`. On ordered replica functions set

\[
U_\sigma F(x)=F(x_{\sigma(1)},\ldots,x_{\sigma(r)}).
\]

With function composition of permutations, `U_σ U_τ=U_(στ)` and
`D_σD_τ=D_(στ)`. These conventions fix every inverse below.
For ordered `x,y` under `π_r=π^⊗r`, put

\[
\alpha_\sigma(x,y)=\prod_{i=1}^r p_N(x_i,y_{\sigma^{-1}(i)}),
\qquad
q_N^{(r)}(x,y)=\frac1{r!}\sum_{\sigma\in S_r}\alpha_\sigma(x,y),
\]
\[
\mu_\sigma(x,y)=
\frac{\alpha_\sigma(x,y)}{\sum_\tau\alpha_\tau(x,y)},
\qquad
R_N^{(r)}(x,y)=\sum_\sigma\mu_\sigma(x,y)D_\sigma.
\tag{2}
\]

The density `q_N^(r) π_r⊗π_r` is a probability with both marginals
`π_r`. It is obtained by sampling `r` actual complete physical slabs and
then uniformly relabeling their right endpoints. This is an exact replica
symmetrization, not a replacement of any original category prior. The
conditional permutation law is precisely `μ`. Its matrix average has
norm at most one.

Every `α_σ` contains the same Perron factor

\[
\lambda_0^{-rN}
\prod_i[\Omega(x_i)\Omega(y_i)]^{-1}.
\]

It cancels in `μ`, so the latter is computed from the `r!` products
`∏_i K_N(x_i,y_(σ⁻¹(i)))`. The actual outer law and source Gram retain
`Ω²` in every replica. Endpoint Gauss invariance of `K_N` gives independent
endpoint gauge invariance of each weight in (2).

## 3. Invariant projection, physical semigroup and complete norm matching

On `L²(π_r;V_r)` define

\[
E_r=\frac1{r!}\sum_\sigma U_\sigma\otimes D_\sigma.
\tag{3}
\]

This is an orthogonal projection: the inverse permutation proves
selfadjointness, and in its squared group average each product group
element occurs exactly `r!` times. It commutes with `P_N^⊗r⊗I` because
the one-copy transfers are identical. Direct change of integration
variables shows that the matrix kernel in (2) is exactly

\[
\mathcal T_N^{(r)}
=(P_N^{\otimes r}\otimes I)E_r.
\tag{4}
\]

In particular it is selfadjoint PSD and
`T_N^(r) T_M^(r)=T_(N+M)^(r)`. Its positive scalar majorant is
`Q_N^(r)=P_N^⊗r Π_sym`, a reversible Markov semigroup.
The relation `R_N(y,x)=R_N(x,y)*` follows either from (4) or from
`α_σ(y,x)=α_(σ⁻¹)(x,y)`.

The all-vacuum tensor `1^⊗r` carries only the trivial replica
representation. Since the standard fiber has no invariant vector,
`E_r` annihilates `1^⊗r⊗V_r`. On its orthogonal complement the largest
eigenvalue of `P_N^⊗r` is `ρ1^N`: every eigenvalue product contains at
least one nonvacuum factor, and all others are at most one. This proves
`||T_N^(r)||≤ρ1^N` without assuming a particular electric sector.

For any centered source `f∈L²(π)`, define the actual isometry

\[
\boxed{\quad
J_r f(x)=\frac1{\sqrt{r-1}}\sum_{j=1}^r v_j f(x_j).
\quad}
\tag{5}
\]

Indeed `Σ_j v_j=0`, `Σ_j||v_j||²=r−1`, and independence of the copies
under their **stationary product probability** makes all cross terms of
centered sources zero. This proves `||J_rf||²=||f||²`. Relabeling both
the coordinate index and its fiber vector shows `E_r J_rf=J_rf`.
Because `P_N1=1`, applying the product transfer yields

\[
\mathcal T_N^{(r)}J_rf=J_rP_Nf.
\tag{6}
\]

Taking `f` to be a first excited eigenvector saturates the upper bound:

\[
\boxed{\quad
\|\mathcal T_N^{(r)}\|
=\rho_1^N=\|P_N|_{1^\perp}\|,\qquad r\geq2.
\quad}
\tag{7}
\]

No knowledge of `λ1` is needed to define this channel or its source lift.
For arbitrary sources, constants cancel and the full Gram is

\[
\langle J_rf_a,J_rf_b\rangle
=\operatorname{Cov}_{\pi}(f_a,f_b).
\tag{8}
\]

All neutral and electric excitations are included. In the special case
`r=2`, the fiber is one-dimensional with the sign representation and
(4) is precisely EX1. For `r=3`, (4) is an **actual two-dimensional
matrix message**, rather than a finite Gram matrix whose physical fiber
representation has merely been assumed.

## 4. Safe and unsafe scalar reductions

Keeping a scalar character average loses the directional statement.
For any nontrivial irreducible real representation of dimension `d`,
averaging the character against `U_σ` gives the isotypic projector
divided by `d`. If one also normalizes the character by `d`, the scalar
operator is that projector divided by `d²`. Such a contraction contains
a representation normalization factor, not automatically a physical
decay rate. The matrix construction (3) has an actual unit invariant
projector and the exact equality (7); no compensating guess is needed.

Ordered replicas are the default and retain coincidences in atomic
controls. Passing to unordered continuous tuples requires a measurable
ordering section and a fiber frame transforming by `D_σ`; its probability
has the corresponding `r!` factor off the null collision set. We make no
unordered-kernel claim that drops this frame or normalization.

## What is paid and what is open

The Wilson representation admission required by SMA20 PM4–PM5 is now
explicitly paid for the replica channel, including the neutral complement
and physical Perron normalization. EX5 computes its local loss from the
six actual weights when `r=3`; EX3 applies to its exact blocked matrix
bridges. Quantitative physical-time loss, source completion along
refinement, spatial extension and the continuum theory remain **OPEN**.
