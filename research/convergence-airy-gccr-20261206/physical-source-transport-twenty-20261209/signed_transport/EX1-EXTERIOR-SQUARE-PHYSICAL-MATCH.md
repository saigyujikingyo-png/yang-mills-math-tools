# EX1 — A physically matched two-replica signed channel, including the neutral spectrum

**Final strict event credit: 0.** Incoming ETD38 R1 at
da43e85e6c456b289f5b06a260bd3ed579876578 contains the same actual physical
exchange admission, complete norm and difference-source theorem.
This independent derivation and all checks are preserved, but it is not
a new increment of this publication. See LATE-INTAKE-ETD38.md.

2026-12-09. Baseline `fec2cdf76673dd65e90b7c738928c70026acb23c`.
Status: **PROVED-DRAFT**. This is an exact finite-lattice representation and
source-admission theorem. It does not estimate its contraction uniformly in
the cutoff, prove a mass gap, or identify the new mark with the magnetic
category `m` used in ETD27.

## Obstacle and source return

The previous physical center channel covers electric sectors; the centered
neutral sector requires an additional estimate. SMA20 explicitly forbids
identifying a generic algebraic two-lift with the original magnetic label.
The new mark is instead the permutation of **two complete physical
replicas**. Karlin–McGregor's original determinant construction and its
permutation-pairing proof (1959, §5, Theorem 1) motivate the alternating
kernel. Their positivity/noncollision theorem uses extra ordered-state
hypotheses and is **not** imported. The two-copy identities below are proved
directly by expansion and the compact spectral theorem.

## 1. Actual finite Wilson law and one-copy transfer

Fix a finite spatial torus, positive bare coupling, and one static spatial
magnetic background. Use the actual physical Wilson transfer of ETD33–36,

\[
A=M P_G K M
\]

on the original Haar space, or its gauge-invariant range. All spatial
plaquette factors remain in `M`; the kinetic factors and Gauss averaging
remain in `K,P_G`. Its continuous kernel is strictly positive. The
nonzero spectrum is physical; the raw non-Gauss complement is a null space.
Let `Ω>0` be the normalized Perron vector and `λ0>0` its simple eigenvalue.
Write the other eigenvalues in nonincreasing order, counting multiplicity,
`λ0>λ1≥λ2≥…≥0`. All electric sectors and neutral excitations occur in this
list. The original center symmetries commute with `A` and the Perron vector
is neutral. No comparison between differently normalized magnetic
backgrounds is made.

For an integer physical propagation length `N≥1`, let `K_N` be the
complete continuous kernel of `A^N`, after integrating every internal
continuous link. The exact Doob transfer is

\[
\pi(dx)=\Omega(x)^2dx,\qquad
p_N(x,y)=\frac{K_N(x,y)}{\lambda_0^N\Omega(x)\Omega(y)},\qquad
P_Nf(x)=\int p_N(x,y)f(y)\,\pi(dy).
\tag{1}
\]

It is a reversible positive-semidefinite Markov operator. Its centered
norm is `q_N=(λ1/λ0)^N`. Neither a numerical approximation to `Ω` nor a
different cap measure is substituted for `π`.

## 2. Positive common replica law and the actual sign posterior

Work first on **ordered** pairs `x=(x1,x2)`, with stationary probability
`π₂=π⊗π`. Put

\[
\alpha_N(x,y)=p_N(x_1,y_1)p_N(x_2,y_2),\quad
\gamma_N(x,y)=p_N(x_1,y_2)p_N(x_2,y_1),
\]
\[
q_N^{\rm ev}(x,y)=\frac{\alpha_N+\gamma_N}{2},\qquad
\xi_N(x,y)=\frac{\alpha_N-\gamma_N}{\alpha_N+\gamma_N}.
\tag{2}
\]

Every denominator is positive. The joint probability is
`q_N^ev(x,y) π₂(dx)π₂(dy)`. Both its marginals are exactly `π₂`. An
actual binary association mark `ε` has conditional probabilities
`Pr(ε=+1|x,y)=α_N/(α_N+γ_N)` and `Pr(ε=−1|x,y)=γ_N/(α_N+γ_N)`.
Thus `ξ_N=E[ε|x,y]`, with no rare-category normalization.

The common Perron factors cancel **only in the posterior**:

\[
\xi_N(x,y)=
\frac{K_N(x_1,y_1)K_N(x_2,y_2)-K_N(x_1,y_2)K_N(x_2,y_1)}
{K_N(x_1,y_1)K_N(x_2,y_2)+K_N(x_1,y_2)K_N(x_2,y_1)}.
\tag{3}
\]

The positive outer law still contains the actual `Ω²`; cancellation in
(3) is not permission to replace that law. These are two copies of the
same interacting physical slab. No faces within a copy are removed and no
internal link is exchanged between independently chosen gauge coordinates.

Let `S f(x1,x2)=f(x2,x1)`, `Π±=(I±S)/2`. The even and signed operators
from (2) are exactly

\[
Q_N=(P_N\otimes P_N)\Pi_+,
\qquad T_N=(P_N\otimes P_N)\Pi_-.
\tag{4}
\]

Indeed the crossed kernel is `(P_N⊗P_N)S`, which proves (4), including
the factor `1/2`. Both `Q_N` and `T_N` are selfadjoint PSD; only `Q_N`
is Markov. They satisfy the exact physical-time identities

\[
Q_NQ_M=Q_{N+M},\quad T_NT_M=T_{N+M},\quad Q_NT_M=0.
\tag{5}
\]

Expansion of (5) is the two-variable Cauchy–Binet/Andréief identity.
One must retain the full determinant before subsequent integration.

## 3. Exact full physical spectrum matching

Let `g0=1,g1,g2,…` be an orthonormal physical eigenbasis of `P_1` in
`L²(π)`, with eigenvalues `ρ0=1,ρj=λj/λ0`. The antisymmetric vectors

\[
g_i\wedge g_j=\frac{g_i(x_1)g_j(x_2)-g_j(x_1)g_i(x_2)}{\sqrt2},
\qquad i<j,
\]

form a complete orthonormal basis of the antisymmetric tensor space.
Their `T_N` eigenvalues are `(ρiρj)^N`. Every such product is at most
`ρ1^N`, and the pair `(i,j)=(0,1)` attains it. Therefore

\[
\boxed{\ \|T_N\|_{L^2(\pi_2)\to L^2(\pi_2)}
=\left(\frac{\lambda_1}{\lambda_0}\right)^N
=\|P_N|_{1^\perp}\|.\ }
\tag{6}
\]

Null non-Gauss modes do not change this equality. The statement covers
the whole first nonvacuum physical spectrum, including a first excitation
in the neutral sector. It does not require deciding which electric sector
contains that excitation.

More concretely, for every centered physical source `f`, the isometry

\[
J_2f(x_1,x_2)=\frac{f(x_1)-f(x_2)}{\sqrt2}
\tag{7}
\]

satisfies `T_N J₂f=J₂ P_Nf`. For a finite family of arbitrary physical
sources, constants cancel in (7), and its full Gram is precisely
`G_ab=Cov_π(f_a,f_b)` (sesquilinear convention). No special Wilson-loop
degree, source support, or original magnetic target parity is imposed.
The genuine stationary source law is still required.

On the original Haar space, (7) is the bivector
`(F⊗Ω−Ω⊗F)/√2`, with `F=Ωf`. This explains why an unweighted Haar
source law cannot replace (1).

## 4. Gauge invariance, ordering and coincident pairs

Because the complete kernel `K_N` is Gauss projected at both ends, every
factor in (3) is invariant under independent endpoint gauge transformations
of each replica. Thus the posterior is invariant without aligning raw
links. Reordering one endpoint pair changes the sign of `ξ_N` and of the
corresponding antisymmetric source; the operator and quadratic forms are
unchanged.

One may instead work on unordered distinct pairs. For the continuous Haar
law the coincidence diagonal has `π₂` measure zero. Choose a measurable
orientation section `F` and push `π₂` forward to the unordered space;
its representative density on `F` is `2π₂`. The kernels there remain
`(α+γ)/2` and `(α−γ)/2`, integrated against this pushed-forward probability.
An orientation change conjugates the signed operator by a diagonal sign.
This removes a common factor-two error. The ordered formulation is valid
also for atomic controls: keep their diagonal states, on which the signed
operator vanishes, instead of discarding their mass.

## 5. Exact interface with the inherited posterior Gram

For SMA20's convention `B=T_N* T_N`, `D=Q_N*Q_N`, one has

\[
B=T_{2N},\quad D=Q_{2N},\quad B^k=T_{2kN},\quad D^k=Q_{2kN},
\]
\[
J_k(x)=\int q_{2kN}^{\rm ev}(x,y)\xi_{2kN}(x,y)^2\,\pi_2(dy).
\tag{8}
\]

The transported source matrix of SMA20 PM2 is consequently

\[
H_{ab}=\int [Q_{2kN}J_k](x)
\overline{J_2 f_a(x)}J_2f_b(x)\,\pi_2(dx).
\tag{9}
\]

This is now a physically matched instance of that interface, not a generic
auxiliary marker. A bound on (9), plus a paid complete-source remainder,
would bound (6). Equations (6)–(9) supply matching, not the missing bound.
At a fixed physical time one must use `Na→τ>0`; neither a microscopic
`N` nor an auxiliary posterior repetition count is automatically `τ`.

## Remaining gate

Estimate actual signed source transport at fixed positive physical time
under `π₂`, uniformly along refinement. EX2 shows that an unsigned
posterior-occupation estimate can be too strong even for a gapped control;
EX3 records a loss discarded by squaring before complete bridge integration.
Spatial extension, vacuum/continuum construction and the physical mass gap
remain **OPEN**.
