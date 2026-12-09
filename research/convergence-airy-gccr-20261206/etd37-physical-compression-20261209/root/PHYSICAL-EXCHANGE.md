# R1 — An actual exchange-marked law for the complete physical gap

2026-12-09; baseline `fec2cdf76673dd65e90b7c738928c70026acb23c`.
Status: **PROVED-DRAFT**, pending scoped review. This is an admission theorem,
not an estimate of the physical gap. Exterior powers, tensor spectra and the
difference lift are standard mathematics; their use alone is not a new event.
The new return is the actual Wilson/cap law, complete physical sector coverage,
and matching posterior with its true marginals retained.

## 1. Fixed contract

Let X be the finite original spatial-link configuration space with normalized
product SU(2) Haar measure ν. Fix an admitted static magnetic background and
the actual positive physical transfer

\[
 A=M P_G K M,
\]

where P_G is the complete Gauss projector, K the original kinetic convolution,
and M the original positive magnetic half factor. Its continuous strictly
positive kernel is separately gauge invariant in both endpoints. On the
physical Hilbert space its eigenvalues are
λ₀>λ₁≥λ₂≥⋯≥0, and the normalized Perron function Ω is positive with
∫Ω²dν=1. Non-Gauss vectors have eigenvalue zero and are not additional
physical sectors. A legal restricted/pinned transfer can be substituted only
with its own Hilbert space, kernel, Perron function and normalization.

For an integer N≥1 put L=A^N and define the actual vacuum Doob kernel

\[
 p(x,y)=\frac{L(x,y)}{\lambda_0^N\Omega(x)\Omega(y)},
 \qquad d\pi(x)=\Omega(x)^2d\nu(x).
 \tag{R1.1}
\]

Thus P is a reversible positive semidefinite Markov operator on L²(π),
unitarily equivalent to A^N/λ₀^N. Its physical centered norm is

\[
 q_N=\|P-\Pi\|=(\lambda_1/\lambda_0)^N.
\]

Keeping full original X avoids a gauge-section Jacobian. The zero non-Gauss
subspace has no effect on this norm. At finite lattice size π is nonatomic.

## 2. Quotient of two complete physical replicas

Take two independent copies of this ACTUAL Markov law. The global swap is
τ(x₁,x₂)=(x₂,x₁). Let Y=(X²\diag)/{1,τ}, let \barπ be the pushforward of π²,
and choose a measurable representative r_y=(x₁,x₂) for each unordered pair.
The diagonal has π² measure zero. No linkwise swapping, independent-plaquette
replacement, gauge fixing, or altered Wilson action is performed.

For representatives r_y=(x₁,x₂), r_z=(z₁,z₂), write

\[
 a(y,z)=p(x_1,z_1)p(x_2,z_2),\qquad
 b(y,z)=p(x_1,z_2)p(x_2,z_1).
\]

Define a positive probability measure on Y×Y×{0,1} by

\[
 d\Gamma(y,z,0)=\tfrac12a(y,z)d\bar\pi(y)d\bar\pi(z),\qquad
 d\Gamma(y,z,1)=\tfrac12b(y,z)d\bar\pi(y)d\bar\pi(z).
 \tag{R1.2}
\]

Both endpoint marginals are exactly \barπ. Indeed the even quotient kernel
Q=(a+b)/2 is the restriction of P⊗P to symmetric functions and Q1=1.
The factors 1/2 in (R1.2) are required by the pushforward probability measure;
they must not be removed by silently switching to half of π².

For the bounded mark σ=(-1)^h, its true posterior and signed kernel are

\[
 \xi(y,z)=\mathbb E[\sigma\mid y,z]=\frac{a-b}{a+b},\qquad
 S(y,z)=Q(y,z)\xi(y,z)=\frac{a-b}{2}.
 \tag{R1.3}
\]

## 3. Complete norm, including the centered neutral sector

The unitary U:L²(\barπ)→L²(π²)_anti assigns Uf(r_y)=f(y) and
Uf(τr_y)=-f(y). Direct integration over the two target orderings gives

\[
 US=(P\otimes P)U.
 \tag{R1.4}
\]

If {φ_i} is a complete eigenbasis for P with ρ₀=1, the normalized wedges
(φ_i⊗φ_j-φ_j⊗φ_i)/√2, i<j, have eigenvalues ρ_iρ_j. They span the
antisymmetric Hilbert space. Every ρ_i lies in [0,1], so

\[
 \boxed{\|S\|=\|P-\Pi\|=q_N.}\tag{R1.5}
\]

The upper bound follows from ρ_iρ_j≤ρ₁. Equality is attained by 1∧φ₁.
In a degenerate limiting setting use the spectral theorem/approximate maximizers;
the finite Wilson compact operator has the displayed eigenbasis. This identifies
the whole physical nonvacuum norm, including neutral excitations, rather than
only a nontrivial electric character. The inherited signed-power/source-Gram
theorems are now legally applicable to Γ. Their estimates are still unpaid.

For each centered source f, its difference lift

\[
 (Df)(y)=\frac{f(x_1)-f(x_2)}{\sqrt2}
\]

is an isometry and SD=DP. In particular, arbitrary linear combinations and
all physical electric sectors remain. The subspace 1∧L²₀(π) already attains
the required norm. Enlarging to the full exterior square causes no stronger
spectral demand because the remaining eigenvalues are products ≤q_N².

## 4. Posterior endpoint cancellation, with the outer law retained

The matching cross ratio has no Perron denominator:

\[
 \frac{a}{b}
 =\frac{L(x_1,z_1)L(x_2,z_2)}{L(x_1,z_2)L(x_2,z_1)},\qquad
 \boxed{\xi=\tanh\!\left(\frac12\log\frac{a}{b}\right).}
 \tag{R1.6}
\]

For N=1, L(x,z)=M(x)G(x,z)M(z) with G the actual Gauss-integrated kinetic
kernel. Every magnetic endpoint factor also cancels from (R1.6). It remains
in Ω, π, Q and Γ. This is NOT removal of the magnetic dynamics. For N>1
the internal magnetic factors in L remain even in the cross ratio.

A change of representative r_y↦τ^{ε(y)}r_y multiplies S(y,z) by
(-1)^{ε(y)+ε(z)}. It changes neither the norm nor closed-cycle sign products.
This is a permutation section change, distinct from a physical gauge choice.

## 5. Computable Perron caps without a false marginal

Let u>0 be an admitted gauge-invariant cap and r(x)=(Lu)(x)/u(x). Define

\[
 Z_u=\int u^2r\,d\nu,\qquad
 d\pi_u=Z_u^{-1}u^2r\,d\nu,\qquad
 p_u(x,z)=\frac{Z_u L(x,z)}{u(x)u(z)r(x)r(z)}.
 \tag{R1.7}
\]

This is exactly the density relative to π_u of the Markov transition
L(x,z)u(z)/(u(x)r(x)) dν(z). It is reversible and positive semidefinite
(a positive multiplication congruence of L). Apply §§2–3 to P_u using
π_u and its own quotient. Then

\[
 \|S_u\|=\|P_u-\Pi_u\|,
\]

and the posterior cross ratio is STILL precisely (R1.6); u,r,Z_u cancel.
The earlier SIGNED20-R3 physical comparison, with its proved κ and same
L/cap hypotheses, can therefore be composed as

\[
 q_N\le\|S_u\|/\kappa.
\]

No new comparison constant is claimed here. Crucially, the cap exchange law
uses π_u, not an assumed vacuum law. This makes a finite source calculation
concrete without inferring an unknown Ω.

## 6. An immediate obstruction retained at zero extra event credit

The even reference Q is not automatically fast. Its symmetric spectrum contains
ρ_iρ_j for i≤j. After the single constant mode is removed, its largest value
is ρ₁, witnessed by (φ₁(x₁)+φ₁(x₂))/√2. Hence

\[
 \boxed{\|Q-\bar\Pi\|=q_N.}\tag{R1.8}
\]

Any proposal that first assumes a uniformly mixing even exchange reference has
assumed an equivalent original physical-gap estimate. This algebraic corollary
is a guard within R1, not another ETD event. Signed cycles may help only if they
are controlled with actual source budgets without presupposing that mixing.

## 7. Sources, scope and follow-up

Primary proof mechanisms actually opened 2026-12-09:

- Keith Conrad, [Exterior Powers](https://kconrad.math.uconn.edu/blurbs/linmultialg/extmod.pdf),
  §5, Theorem 5.1 and its proof: induced maps, composition, and minors.
- Michael Taylor, [Outline of Functional Analysis](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/appenda.pdf),
  §6, equations (6.38)–(6.40): exterior powers of compact operators and products
  of singular values. The spectral step above is separately proved.
- Peter J. Forrester, [arXiv:1806.10411](https://arxiv.org/pdf/1806.10411),
  §2.2 proof of Andréief and the N=2 identity (2.4): continuous determinant
  composition and difference forms. Used to audit the normalization, not as
  a physical Wilson theorem.

SciSpace discovery for exterior/determinant transfer spectra returned unrelated
Ruelle/kneading determinants; none was used as proof. Public three-lab refresh
is logged at the packet level and counts zero. This derivation makes no claim
that those labs ran or reviewed this result.

Next obstacle: exchange sign frustration may occur even in a completely
Abelian physical model. Test the actual continuous U(1) Wilson transfer, not
only an arbitrary three-state matrix, before interpreting S-cycle signs as
non-Abelian dynamics. The eventual quantity remains an actual full-source
signed contraction at fixed physical time, uniform along refinement.
