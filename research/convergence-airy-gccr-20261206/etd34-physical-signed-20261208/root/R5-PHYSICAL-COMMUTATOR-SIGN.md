# R5 — a Haar-integrated non-Abelian sign cycle in physical sources

Status: **PROVED-DRAFT**, exact two-loop commutator Wilson control. This
does not replace the original four-dimensional lattice or prove its phase
occupation. Its purpose is to distinguish actual noncommuting holonomy
interference from raw-link gauge-coordinate locking, and to identify the
precise basis-dependence of a resulting sign certificate.

## 1. The reduced physical model, with its scope fixed

Take the one-vertex two-loop graph with U,V in SU(2), product probability
Haar, and the single commutator Wilson weight

\[
 W(U,V)=\tfrac12\operatorname{Tr}(UVU^{-1}V^{-1}),\qquad
 G_\gamma=e^{\gamma W},\qquad\gamma>0.                       \tag{1}
\]

This is the exact magnetic cell of a one-cell two-dimensional torus.
The gauge action is simultaneous conjugation. Independent center flips
U -> -U and V -> -V leave W unchanged. Both continuous variables are
fully Haar integrated below. No gauge fixing, discrete replacement of
SU(2), or frozen independent physical environment is involved.

Let chi_1 denote the ordinary spin-one character (dimension three):
chi_1(U)=4u0^2-1. The following real gauge-invariant functions are
orthonormal in L2(SU(2)^2):

\[
 f_0=1,\qquad f_a=\chi_1(U),\qquad
 f_c=\chi_1(U)\chi_1(V).                                   \tag{2}
\]

They are physical kinetic eigenfunctions and all lie in the neutral center
sector. They form a three-source subspace, not the complete physical space.
Its off-diagonal matrix entries will be exact entries of the full magnetic
operator, not the exponential of a compressed generator.

Source mechanism: Burgio et al., hep-lat/9911019v1, section 2 eqs. (1)--(4)
and section 3 eq. (5), gives the full invariant-tensor Haar construction of
physical matrix elements. Lange et al., arXiv:1502.06299v3, definitions 2.3
and 3.1 and eqs. (2.10)--(2.11), supplies the cycle-sign/rephasing mechanism
already read for R2. The actual cell calculation and full-exponential error
below are new returns here; neither paper is cited as proving them.

## 2. Exact continuous moments

Write U=(u0,u), V=(v0,v) as unit quaternions. Direct quaternion
multiplication gives

\[
 W=1-2\bigl(|u|^2|v|^2-(u\cdot v)^2\bigr).                  \tag{3}
\]

Conditional on u0,v0, the two vector directions are independent uniform
S2 directions, so E[(u dot v)^2 |u0,v0]=|u|^2|v|^2/3. Put
a=4u0^2-1 and b=4v0^2-1. Then

\[
 \mathbb E[W\mid u0,v0]
 =\tfrac14+\tfrac14 a+\tfrac14 b-\tfrac1{12}ab.              \tag{4}
\]

The exact character moments are E a=0, E a^2=1, E a^3=1, and similarly
for b. They follow either from character orthogonality/fusion or directly
from the S3 moments in R4. Thus

\[
 \boxed{\langle f_0,W f_a\rangle=\tfrac14,\quad
 \langle f_a,W f_c\rangle=\tfrac16,\quad
 \langle f_c,W f_0\rangle=-\tfrac1{12}.}                     \tag{5}
\]

The closed triangle product is -1/288. Every f is itself gauge invariant,
so this negative cycle is not produced by comparing different local
gauge coordinates in independent replicas.

## 3. The sign persists in the full exponential on a proved interval

Let B_ij(gamma)=<f_i,exp(gamma W) f_j>. Since |W|<=1 and the sources are
orthonormal, for i!=j,

\[
 |B_{ij}(\gamma)-\gamma\langle f_i,Wf_j\rangle|
 \le e^\gamma-1-\gamma
 \le\frac{\gamma^2}{2(1-\gamma)},\qquad0<\gamma<1.           \tag{6}
\]

The last bound follows termwise from 1/n!<=1/2 for n>=2. For
0<gamma<=1/8, the right side divided by gamma is at most 1/14.
Consequently

\[
 B_{0a}\ge\tfrac5{28}\gamma>0,\qquad
 B_{ac}\ge\tfrac2{21}\gamma>0,\qquad
 B_{c0}\le-\tfrac1{84}\gamma<0,\qquad
 \boxed{B_{0a}B_{ac}B_{c0}<0.}                               \tag{7}
\]

No truncation of exp(gamma W) is substituted into (7); its complete
remainder is paid in (6). All magnetic return paths are retained.

To place this in a true physical transfer, let K be the ordinary product
of two normalized SU(2) Wilson kinetic convolutions at any temporal
coupling beta_t>0. It commutes with the gauge projection. Set
M=exp(gamma W/2), A=P_G M K M P_G and
B_phys=P_G K^(1/2) exp(gamma W) K^(1/2) P_G.
Their nonzero spectra coincide by X*X versus XX*, X=M K^(1/2) on the
physical space. On (2) the kinetic eigenvalues are 1,r,r^2, where
r=I_3(beta_t)/I_1(beta_t)>0. The three entries in (7) are multiplied
by sqrt(k_i k_j), so their triangle product is multiplied by r^3>0.
The negative triangle is therefore present in exact matrix elements of
an actual positive physical transfer representation.

## 4. Which invariance has actually been proved

Under individual complex rephasings f_i -> exp(i theta_i) f_i, each matrix
entry acquires exp(i(theta_j-theta_i)), and their product around the
triangle is unchanged. Therefore no diagonal phase choice can turn all
three entries into nonnegative real numbers. This is a definite obstruction
to entrywise positivity in this fixed physical character family.

Under general unitary mixing of sources, individual graph edges and cycle
signs need not survive. The full positive operator can be diagonalized.
We do not claim a basis-independent sign problem, a lower bound on the
configuration-space center cycle loss of R2, or a physical mass gap.
In particular, these neutral sources do not detect a nontrivial electric
center character by themselves.

For U(1) on the same two-loop commutator cell, UVU^-1V^-1=1 exactly.
The magnetic multiplier is the scalar exp(gamma), so every off-diagonal
entry between orthogonal Fourier sources is zero and this mechanism is
absent. The SU(2) distinction in (3)--(7) is actual noncommutation of
holonomies after Haar integration, not raw-coordinate exchange activation.

## 5. Next unresolved use

This cell is a controlled detector of the kind of signed interference
that positive-kernel coordinate arguments erase. Embedding enough such
interference into the full physical R2/R3 channel with a uniform, source-
complete norm loss remains OPEN. The cell is not a marginal of the target
four-dimensional model without a proved comparison, and its small-gamma
interval is not the isotropic beta -> infinity refinement regime.

Primary sources:
[Burgio et al.](https://arxiv.org/pdf/hep-lat/9911019),
[Lange et al.](https://arxiv.org/pdf/1502.06299).
