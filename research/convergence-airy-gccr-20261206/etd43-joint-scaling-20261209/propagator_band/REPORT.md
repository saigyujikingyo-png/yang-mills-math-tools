# Full physical-time charge bands: a positive obstruction and a signed repair

**Status:** PROVED-DRAFT. Analytic bounds are supplied below. Numerical
examples are diagnostics, not interval spectral certificates. Main target
`P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING` remains OPEN.

## 1. Actual-law contract and inherited inputs

On a finite original three-dimensional spatial SU(2) lattice use the full
Gauss physical Hilbert space, all original Wilson magnetic plaquettes, and
the actual kinetic Gram operator

\[
 V=K^{1/2}M,\qquad G=VV^*,\qquad \lambda=\|G\|>0.
\]

The normalized one-link convolution has coefficients
`c_n(beta)=I_(n+1)(beta)/I_1(beta)`. Take beta>=1 and ordinary periods>=4.
Let `N_x=sum_m m Q_(x,m)` be the doubled partial-left boundary charge at
each of finitely many switch vertices x of one original-edge partition.
The central projectors preserve full Gauss and every global electric center
sector, retain all multiplicities, and commute for distinct switches. On a
shared edge the relevant endpoint left and right actions commute. No partial
group rotation itself is asserted to preserve Gauss.

The upper estimates use the ETD36 positive kinetic tilt, as written out in
ETD42 BW1 §2 and BW2 §1. No reflection positivity is needed. For each x,

\[
 V^*2^{6\Phi_\beta(N_x/3)}V\le512\lambda I,
 \qquad \Phi_\beta(u)=\frac{u(u+2)}{4\beta+u+2}.
 \tag{1}
\]

This form bound includes every physical input, not just a vacuum average.
The proof keeps the same magnetic multiplier when tilting six original
incident links; no independent boundary distribution is inserted. It also
permits fixed magnetic signs in the upper estimates under ETD36's contract.
The vacuum lower bound in §3 uses the ordinary untwisted, unpinned model and
the inherited vacuum-only curvature estimate stated there. All inherited
proofs remain drafts; this packet does not independently audit them.

## 2. PB0: band the full block at a cost independent of its time length

Write `X_t=(G/lambda)^t` for real t>=1, by positive spectral calculus. For
integer t=N this is the complete N-step physical transfer in its kinetic
Gram representation. The original Perron normalization is exactly one.

Put `a0=2 log(2)/21`, `b0=2 log(2)/7`, `M_0=1`, and for integers k>=1 set

\[
 B_k=\max\left\{\left(\frac{k}{a_0e}\right)^k,
                  \left(\frac{2k}{b_0e}\right)^{2k}\right\},
 \qquad M_{2k}=512B_k.
 \tag{2}
\]

For m<=3 beta, `6 Phi_beta(m/3)>=2m^2/(21 beta)`; for m>3 beta it is at
least `2m/7`. Maximizing a Gaussian and an exponential gives

`m^(2k) <= B_k beta^k 2^[6 Phi_beta(m/3)]`.

Thus (1), polar decomposition of V, and
`X_t^(1/2)=X_1^(1/2) X_(t-1)^(1/2)` imply

\[
 \|N_x^kX_t^{1/2}\|^2\le M_{2k}\beta^k
 \quad(t\ge1).
 \tag{3}
\]

Every unbounded product is first taken on its natural domain and extended
by (3). The factorization shows that the entire range of X_t^(1/2) lies in
that domain. Equivalently one may use `0<=X_t<=X_1` on truncated charge
forms. There is no differentiation of t or iterative time-step estimate.

Use exactly BW2's nonnegative normalized fourth-Dirichlet-power kernel

\[
 j_w(u)=\frac{|\sum_{j=0}^{w-1}e^{iju}|^4}{(2w^3+w)/3},\qquad
 \mathcal J_{x,w}(T)=\int_{-\pi}^{\pi}
   j_w(u)e^{iuN_x}Te^{-iuN_x}\frac{du}{2\pi}.
 \tag{4}
\]

Its second moment is at most `2 pi^2/w^2`; its Fourier support is
`|k|<=2w-2`. Let `Phi=product_x J_(x,w_x)` and `S=sum_x w_x^(-2)`.
The factors commute, are positive and norm contractive. The BW2
second-difference proof applied using (3) gives

\[
 \boxed{\|X_t-\Phi(X_t)\|\le C_J\beta S,\quad t\ge1,}
 \qquad C_J=2\pi^2(\sqrt{M_4}+M_2).
 \tag{5}
\]

Unlike a central insertion `G^q J_w(G) G^q`, (5) has an exact band in the
*external endpoint* charge labels of the whole block. Unlike
`[J_w(G)]^N`, it is one average of the exact full power, with no factor N
in the error. This distinction does not compute G^N: evaluating its full
block matrix elements, all residual multiplicities and physical dynamics
remains an actual task. (5) is credited as a zero-count refinement of BW2,
not a new ETD event.

Finite-lattice G is compact (the original kinetic factor is smoothing and
M is bounded), so all conjugation integrals here are norm integrals of
compact operators. Alternatively the displayed bounded commutators give
norm continuity directly. Joint finite-charge projectors converge strongly,
commute with all phase maps, and preserve all bounds, which justifies each
second-difference identity without an unproved generator domain assertion.

## 3. PB1: every positive finite-band phase average has a quadratic price

### 3.1 An exact Fourier coefficient obstruction

Let mu be any probability on the circle with `mu_hat(k)=0` for `|k|>W`,
where W is a nonnegative integer. Fourier uniqueness says mu has a
nonnegative trigonometric-polynomial density h of degree at most W, with
mean one. For every integer k>=1,

\[
 \boxed{|\widehat\mu(k)|\le
 \cos\frac{\pi}{\lfloor W/k\rfloor+2}.}
 \tag{6}
\]

For k>W the right side is zero. Here is the needed proof. Fejer–Riesz
factorization writes h as `|sum_(j=0)^W a_j exp(iju)|^2`, with
`sum |a_j|^2=1`. Its kth coefficient is the quadratic form of the kth
power of the finite shift. Split the indices into residue classes modulo
k. Each chain has length at most `floor(W/k)+1`. After a diagonal phase
rotation, the real part of each shift is half the path adjacency matrix;
its orthogonal sine eigenvectors have eigenvalues
`cos(l pi/(chain_length+1))`. Its numerical radius is therefore at most
the bound in (6), and summing chain norms proves (6). This reproduces the
source mechanism rather than importing a Wilson assertion.

### 3.2 From actual magnetic coherence to a finite-beta lower bound

Let Omega be the normalized actual Perron vector, and
`P=|Omega><Omega|`. Suppose at the chosen switch an actual crossing face
obeys the inherited vacuum-only estimate

\[
 d=\langle\Omega,(1-W_p)\Omega\rangle\le C_{\rm vac}/\beta.
 \tag{7}
\]

ETD40-CBDV BA3 proves for every normalized vector with this deficit, on the
full original Haar/Gauss space,

\[
 p_m=\|Q_m\Omega\|^2\le\alpha,
 \qquad \alpha=\min\{1,\sqrt{2C_{\rm vac}/\beta}\}.
 \tag{8}
\]

Only this vacuum statement is needed: no all-window or reflection-positive
input is silently used. All multiplicities are inside Q_m Omega.

Choose an integer h>=1 for which
`zeta=1-(2h-1)alpha>0`, and put

\[
 r=\cos\frac{\pi}{\lfloor W/h\rfloor+2},\qquad
 \delta=1-\sqrt{1-\zeta(1-r^2)}.
 \tag{9}
\]

For two independent draws from the *same scalar marginal* p (only an
algebraic device), `Pr(|m-n|>=h)>=zeta`. No actual boundary sites or
Wilson configurations are declared independent. Apply (6) to those pairs.
For the positive phase average `sigma=Phi_mu(P)`, direct orthogonality of
the complete Q_m sectors gives

\[
 \langle\Omega,\sigma\Omega\rangle
 =\sum_{m,n}p_mp_n\operatorname{Re}\widehat\mu(m-n)
 \le1-\zeta(1-r),
 \tag{10}
\]

\[
 \operatorname{Tr}\sigma^2
 =\sum_{m,n}p_mp_n|\widehat\mu(m-n)|^2
 \le1-\zeta(1-r^2).
 \tag{11}
\]

The phase integral is trace norm continuous on this rank-one input;
sigma is a trace-one positive operator. Consequently

\[
 \boxed{\|P-\Phi_\mu(P)\|\ge\zeta(1-r)
       \ge\frac{2\zeta h^2}{(W+2h)^2},}
 \tag{12}
\]

\[
 \boxed{\|\Phi_\mu(P)\|\le1-\delta,\qquad
 \delta\ge\frac{\zeta h^2}{(W+2h)^2}.}
 \tag{13}
\]

For (12), use `1-cos x>=2x^2/pi^2` on [0,pi/2]. For (13), use
`1-sqrt(1-y)>=y/2` and `1-r^2>=1-r`. At beta large enough that
alpha<=1/16, choose `h=floor(1/(8 alpha))`. Then `h>=1/(16 alpha)` and
zeta>=3/4, so both bounds have order

\[
 \frac{\beta}{(W+c\sqrt\beta)^2}
 \tag{14}
\]

with explicit constants through (8)–(13). This is a finite-beta,
all-positive-kernel obstruction for the actual interacting vacuum. It is
stronger in scope than BW3's specific Jackson/cold-first sharpness, while
depending on the explicitly inherited vacuum-curvature estimate.

Let `q_t=||X_t-P||=(lambda_1/lambda)^t` for the complete physical space.
The positive spectral inequality
`X_t<=q_t I+(1-q_t)P` and unitality give the additional bound

\[
 \boxed{1-\|\Phi_\mu(X_t)\|\ge(1-q_t)\delta.}
 \tag{15}
\]

At fixed physical time this is informative if the true q_t has a margin;
it is not a proof of that margin. At fixed finite lattice, q_t tends to
zero as t tends to infinity, and (13) is the limiting Perron loss. These
quantifiers prevent a new circular mass-gap claim.

The theorem concerns positive phase averages with finite Fourier support.
It is not a lower bound for arbitrary optimized band matrices with altered
diagonal blocks, all possible boundary ansatzes, or general algorithms.
There is no additive many-vertex lower bound without further joint-law
input; (8) alone does not supply independence across vertices.

## 4. PB2: collective signed cancellation at fixed correction order

The positive-kernel obstruction suggests paying signs explicitly. For a
fixed integer r>=1, apply one Boolean polynomial to the *joint* channel
Phi in (5):

\[
 \mathcal B_r=I-(I-\Phi)^r
 =\sum_{j=1}^r(-1)^{j+1}{r\choose j}\Phi^j.
 \tag{16}
\]

This is not the product of r-corrected local maps. Its map norm is at most
`2^r-1`, independent of the number of switches. It preserves Hermiticity,
charge diagonal blocks, Gauss, all electric center sectors, and every
internal multiplicity. If the joint multiplier of Phi on two complete
charge blocks is z, the multiplier of B_r is `1-(1-z)^r`. Thus it has
exactly the same rectangular endpoint band as Phi, not r times the band.

### 4.1 Complete mixed commutators, with explicit fixed-r constants

For a multi-index a with `|a|=k`, the commuting joint functional calculus
and weighted arithmetic–geometric mean give

\[
 \prod_xN_x^{2a_x}\le\sum_{a_x>0}\frac{a_x}{k}N_x^{2k}.
\]

Together with (3), this proves
`|| (product_x N_x^(a_x)) X_t^(1/2)||^2 <= M_(2k) beta^k`.
For any list x_1,...,x_r, expanding the 2r commutators and grouping terms
according to the total number k of left multiplications therefore gives

\[
 \|\operatorname{ad}_{N_{x_1}}^2\cdots
      \operatorname{ad}_{N_{x_r}}^2(X_t)\|
 \le D_{2r}\beta^r,
 \quad
 D_{2r}=\sum_{k=0}^{2r}{2r\choose k}
                  \sqrt{M_{2k}M_{4r-2k}}.
 \tag{17}
\]

The list may repeat vertices. None of these moments uses an independent
charge law. The same finite-joint-charge compression as in §2 verifies
all products and extends the bounded forms to the full space. Equation
(17) is an operator norm for arbitrary physical source superpositions.

Write `E_x=I-J_(x,w_x)` and
`C_x=product_(y<x) J_(y,w_y)` in any fixed ordering. Then

`I-Phi=sum_x C_x E_x`.

All these maps commute, and each C_x is contractive. The even
second-difference formula applied r times gives

\[
 \|E_{x_1}\cdots E_{x_r}(X_t)\|
 \le\pi^{2r}D_{2r}\beta^r\prod_{j=1}^rw_{x_j}^{-2}.
\]

Expand `(I-Phi)^r`, retain the commuting contractions C_x, and sum the
positive upper bounds. This proves

\[
 \boxed{\|X_t-\mathcal B_r(X_t)\|
 \le\pi^{2r}D_{2r}\left(\beta\sum_xw_x^{-2}\right)^r,
 \qquad t\ge1.}
 \tag{18}
\]

For r=2 the constant is fully explicit:

`D_4=2 sqrt(M_8)+8 sqrt(M_2 M_6)+6 M_4`.

The dependence on r is intentionally visible. M_(2k) in (2) grows rapidly
with k. **No uniform estimate for r growing with beta, volume or accuracy
is claimed.** The useful fourth-order case fixes r=2 before all limits.
For equal widths at s switches it gives an error at most
`pi^4 D_4 (beta s/w^2)^2`. Hence w of order
`sqrt(beta s) epsilon^(-1/4)` suffices at fixed r=2, with the displayed
constant. It improves tolerance dependence, not the extensive factor s.

### 4.2 Nonpositivity is an actual-model cost, not a bookkeeping issue

For w=2, the exact Jackson coefficients are
`jhat(0)=1`, `jhat(1)=2/3`, `jhat(2)=1/6`, and zero thereafter.
The B_2 coefficients are `1`, `8/9`, `11/36`. The principal Toeplitz
matrix on charge labels 0,1,2 is

\[
 C=\begin{pmatrix}
 1&8/9&11/36\\8/9&1&8/9\\11/36&8/9&1
 \end{pmatrix},\qquad
 \det C=-\frac{2225}{11664}<0.
 \tag{19}
\]

On the actual four-link one-magnetic-face SU(2) model, its full physical
space is the character space. The exact matrix is

\[
 G_\beta(n,m)=c_n^2c_m^2e^{-\beta}
             [I_{|n-m|}(\beta)-I_{n+m+2}(\beta)].
 \tag{20}
\]

All entries are strictly positive: the magnetic factor is `exp(-beta)
exp(beta J_0)`, with J_0 the irreducible nonnegative nearest-neighbor
Jacobi matrix of multiplication by half trace. The actual normalized
Perron vector therefore has strictly positive coefficients a_n. On its
Perron projector, the three-charge principal minor of B_2(P) is
`diag(a_0,a_1,a_2) C diag(a_0,a_1,a_2)`, whose determinant is negative
by (19). Thus the signed corrected approximation is not positive even on
an actual continuous Wilson stationary block. Since X_t tends in norm to
P on this fixed graph, sufficiently long finite actual powers have the
same failure of positivity.

One may use (18) as a rigorously paid Hermitian perturbation in a complete
spectral/norm comparison. One may not use B_r(X_t) as a positive Wilson
measure, a pointwise positive coordinate kernel, or an unmodified input
to a theorem requiring positive residuals. If matrix entries of X_t are
computed with norm error eta, applying B_r amplifies this error by at most
`(2^r-1)eta`, not by a boundary-area exponential. Computing eta on growing
actual graphs is still unpaid.

## 5. Controls, interpretation and remaining gate

All upper estimates are representation regularity plus operator
approximation. Their counterparts hold for Abelian endpoint charges and
for massive Gaussian controls; they do not change a Maxwell soft-mode
dispersion. The complete Maxwell comparison of CBDV IG4 is retained:
fixed physical-time endpoint regularity is compatible with a box gap
tending to zero with box size. The actual one-face SU(2) comparison has
good true contraction while a positive finite band can still lose vacuum
purity. Neither behavior decides the target four-dimensional mass gap.

The concrete gain is that a complete long block can be represented with
a paid endpoint band, without an N-fold error penalty, and that a signed
collective correction has an explicit higher-order price. The obstruction
states exactly why positive averaging cannot give the same tolerance
improvement. No bulk integral, relative magnetic phase, internal
multiplicity dynamics, Perron-normalized physical contraction, spatial
extension or continuum field matching has been assumed away.

For the next attack use r=2 only after obtaining a complete actual block
approximation with an error eta; pay `3 eta` plus (18) in the actual
centered norm. An a priori evaluation of that block or its native positive
residual at fixed physical time remains OPEN. No positive mass constant
has been produced by these estimates.
