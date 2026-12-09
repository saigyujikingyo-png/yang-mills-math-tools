# EX5 — Six actual weights, their assignment constraint, and directional loss

2026-12-09. **PROVED-DRAFT**. All formulas apply to the actual physically
admitted three-replica kernel of EX4. Finite and rotor examples below are
scope controls, not a Gibbs sample of the interacting four-dimensional
Wilson model. Uniform physical-scale occupation of the displayed loss is
**OPEN**.

## Obstacle and primary return

An arbitrary convex average of orthogonal matrices need not be the
posterior of three actual physical slabs. Also, a small scalar trace can
erase an invariant direction. The return retains the six **actual**
assignment weights, identifies their algebraic constraint, and computes
their complete two-dimensional directional loss. The weighted
transposition/one-particle mechanism in Caputo–Liggett–Richthammer,
arXiv:0906.1238v4, §1.1–1.2, motivates a finite weighted graph on replica
indices. Only the displayed Dirichlet form and its direct projection
argument are used; the paper's full Aldous spectral-gap theorem is neither
needed nor imported. Our posterior is nonuniform and is not an equilibrium
interchange process. The proofs here are direct finite algebra.

## 1. The actual weights obey a nontrivial constraint

For `r=3`, write `a_ij=K_N(x_i,y_j)>0` (or the normalized `p_N`). With
EX4's inverse convention,

\[
\alpha_\sigma=\prod_i a_{i,\sigma^{-1}(i)},\quad
Z_{\rm perm}=\sum_\sigma\alpha_\sigma,\quad
\mu_\sigma=\alpha_\sigma/Z_{\rm perm}.
\]

Let `c=(123)`, and denote transpositions by `12,13,23`. Both products
`α_e α_c α_(c⁻¹)` and `α_12 α_13 α_23` contain every one of the nine
matrix entries exactly once. Hence the actual posterior satisfies

\[
\boxed{\quad
\mu_e\mu_c\mu_{c^{-1}}=
\mu_{12}\mu_{13}\mu_{23}.
\quad}
\tag{1}
\]

This restriction must survive any finite posterior control claimed to
come from three physical copies. For positive six weights it is also the
only restriction for representation by **some positive 3×3 assignment
matrix**, a statement much weaker than Wilson admission. To see this,
divide all weights by the identity weight, so the desired identity
assignment is one. Call the two cycle weights `a,b` and the transposition
weights `u,v,w`. Equation (1) becomes `ab=uvw`. The matrix

\[
\begin{pmatrix}
1&u&v\\
1&1&b/u\\
1&a/v&1
\end{pmatrix}
\tag{2}
\]

has exactly those six assignment products, since its `23` product is
`ab/(uv)=w`. No claim is made that every matrix (2) is a restriction of a
PSD physical kernel. In Wilson applications the entries remain the
original fully integrated `K_N`; (2) is only an algebraic audit.

## 2. Exact matrix variance and its relative-support rank

For arbitrary `r`, retain EX4's actual conditional permutation law and
standard matrices, and put `R=Σ_σ μ_σD_σ` on `V_r`. Its left loss is

\[
\boxed{\quad
V_L=I-RR^*
=\frac12\sum_{\sigma,\tau}\mu_\sigma\mu_\tau
(D_\sigma-D_\tau)(D_\sigma-D_\tau)^*.
\quad}
\tag{3}
\]

Expanding the right side proves (3), using `D_σD_σ*=I` and
`Σμ_σ=1`. Fix any `σ0` in the support. For a vector `v`, the nonnegative
sum vanishes exactly when `D_σ*v=D_(σ0)*v` for every supported `σ`.
Equivalently `v` is invariant under the subgroup

\[
H=\langle\sigma_0\sigma^{-1}:\mu_\sigma>0\rangle\leq S_r.
\]

If this subgroup has `c(H)` orbits on the replica index set, its fixed
vectors in `R^r` are precisely vectors constant on each orbit, and its
fixed vectors in `V_r` have dimension `c(H)−1`. Therefore

\[
\boxed{\quad\operatorname{rank}_{V_r} V_L=r-c(H).\quad}
\tag{4}
\]

Transitivity of the relative support group is exactly the condition for
strict local loss in every standard direction. All actual finite Wilson
weights are positive, hence their group is all of `S_r` and the local loss
is positive definite. For each fixed finite lattice compactness gives
some positive minimum, but (4) gives no useful bound on that minimum as
the lattice, coupling or propagation length changes. This is compatible
with the already known finite-lattice Perron gap and does not prove a
physical lower bound.

## 3. A computable weighted graph lower bound

For a transposition `t_e=(ij)`, set

\[
w_e=\sum_\sigma\mu_\sigma\mu_{t_e\sigma},\qquad
L_w=\sum_{e=(ij)}w_e(e_i-e_j)(e_i-e_j)^T.
\tag{5}
\]

In (3) keep only ordered pairs `τ=t_eσ`. On any vector `v`,

\[
\|(D_\sigma-D_{t_e\sigma})^*v\|^2
=\|(I-D_{t_e})v\|^2=2|v_i-v_j|^2.
\]

Distinct transpositions select disjoint ordered pairs. Consequently

\[
\boxed{\quad V_L\succeq L_w|_{V_r}.\quad}
\tag{6}
\]

The factor `1/2` in (3) cancels the factor `2` in the preceding norm;
`w_e` already includes both ordered orientations. If this weighted graph
is connected, its ordinary one-particle spectral gap is a valid
directional reserve. For example, in `r=3`, if
`μ_e,μ_12,μ_23≥δ`, then `w_12,w_23≥2δ²`. The unweighted path on
three vertices has nonzero eigenvalues `1,3`, so `V_L≥2δ²I` on `V_3`.
This is a sufficient criterion, not a necessary one: averaging the three
cycles uniformly gives `R=0` but all the transposition weights in (5)
are zero. The exact formula in the next section retains this case.

## 4. Complete two-dimensional loss from the six true numbers

Use the orthonormal basis

\[
f_1=(1,-1,0)/\sqrt2,\qquad f_2=(1,1,-2)/\sqrt6
\]

and identify `a f1+b f2` with `a+ib`. With `ω=exp(2πi/3)`, the cycle
`c` acts as multiplication by `ω`; the reflections `12,23,13` act as
`−conj(u), exp(iπ/3)conj(u), exp(−iπ/3)conj(u)`, respectively.
Thus the **actual** matrix average acts as

\[
R u=z_\mu u+w_\mu\bar u,
\]
\[
z_\mu=\mu_e+\omega\mu_c+\bar\omega\mu_{c^{-1}},\qquad
w_\mu=-\mu_{12}+e^{i\pi/3}\mu_{23}+e^{-i\pi/3}\mu_{13}.
\tag{7}
\]

Independent rotations of the input and output align the two complex
coefficients to nonnegative real values. In those coordinates the real
matrix is diagonal with entries `|z_μ|+|w_μ|` and `|z_μ|−|w_μ|`.
By continuity this remains valid when a coefficient vanishes. Therefore

\[
\boxed{\quad
\|R\|=|z_\mu|+|w_\mu|,\qquad
\lambda_{\min}(I-RR^*)=1-(|z_\mu|+|w_\mu|)^2.
\quad}
\tag{8}
\]

This is an exact scalar formula for the **worst directional matrix loss**,
not the trace of a response. Its inputs are the six original positive
slab products with constraint (1), including their one actual permanent
normalization. No additional matrix representation is guessed.

## 5. A trace obstruction satisfying the physical assignment constraint

Take a strictly positive reversible three-state kernel with uniform
stationary law and density `p(i,j)=d` on the diagonal, `o` off the
diagonal, where `d+2o=3`, `d>o>0`. It is a PSD Markov transfer; its two
nonvacuum eigenvalues equal `(d−o)/3`. Choose endpoint tuples
`x=(1,2,3)`, `y=(2,1,3)`. The six assignment weights are

\[
\alpha_{12}=d^3,\quad
\alpha_e=\alpha_c=\alpha_{c^{-1}}=do^2,\quad
\alpha_{13}=\alpha_{23}=o^3.
\]

They satisfy (1). The sum of the three cycle matrices and the sum of the
three reflection matrices both vanish on the standard representation.
Hence

\[
R=\frac{d^3-o^3}{d^3+3do^2+2o^3}D_{12},\qquad
\operatorname{tr}R=0,
\qquad \|R\|\longrightarrow1\quad(o/d\downarrow0).
\tag{9}
\]

This is a real PSD Markov-kernel endpoint test, not a measured typical
Wilson event probability. All six posterior masses are strictly positive.
Thus even an exactly zero
trace is consistent with almost no directional loss in the actual
permutation channel, not merely in an arbitrary matrix ensemble.

The same endpoint calculation has a continuous compact control. Choose
three points on a great circle of `S³` forming an equilateral triple
(`x_i·x_j=−1/2` for `i≠j`), use the true SU(2) rotor density
`exp(β x·y)/F0(β)`, and let `y` be the transposed triple. Then
`d=e^β/F0(β)`, `o=e^(−β/2)/F0(β)` and (9) applies exactly. Circle Haar
with the U(1) rotor gives the same ratio. These endpoint points have zero
measure, but continuity gives neighborhoods of arbitrarily small trace
and comparably small directional loss; no probability lower bound for
those neighborhoods is asserted. This is a scope control against an
unjustified non-Abelian interpretation, not a confinement mechanism.

## Actual source-facing target

Use `(8)` pointwise, or the full matrix (3), inside EX3's true blocked CP
and source-variance identities and the isometry `J_3` of EX4. A valid
next estimate must control the original Wilson-weighted source matrix,
not merely the count of transpositions or a trace. The exact admission
and six-weight algebra are paid; physical occupation and signed source
cancellation are still **OPEN**. The weighted-graph estimate (6) does not
borrow an interchange mixing theorem or an independent replica sample of
the internal Wilson links.
