# TT2 — mixed original magnetic/kinetic probes can miss an admitted excitation

2026-12-09. **PROVED-DRAFT**. The actual-model passage inherits SK1/SK2's
complete fixed-graph cold theorem. Limits are beta to infinity for EACH
fixed L, then L to infinity. No simultaneous beta ~ log L assertion.

## 1. Question and a discarded shortcut

CBDV-R2 already preserves every individual original kinetic convolution
K_e: its charge-phase unitary is a function of a partial gauge Casimir,
and each central link convolution commutes with that partial gauge
action. Thus adding pure electric/Casimir data is an immediate zero-count
corollary of R2, not new progress. Moreover R2 did not admit its vector
to a bounded physical-energy window.

We instead test genuinely mixed bounded probes, with a magnetic insertion
on each side of an actual temporal kinetic factor. A complete connected
Wilson graph has a physical excitation which agrees asymptotically with
vacuum on ALL these probes, uniformly in their original locations, although
its complete propagation and vacuum direction differ by a fixed amount
at diameter-order time. No claim is made about arbitrary local spacetime
tomography or every bounded operator on a local algebra.

## 2. Actual graph, physical states, and observables

Use the filled L by L planar disk with free spatial boundary, every
original SU(2) link and face, untwisted Wilson action and exact Gauss
projection. Put ell=L+1 and

\[
A_\beta=M_\beta K_\beta M_\beta,\quad
M_\beta=e^{-\beta\sum_pD_p/2},\quad D_p=1-\tfrac12\operatorname{Tr}U_p.
\]

Here K_beta is the product of normalized original one-link Wilson
convolutions K_{e,beta}. Each K_e is a positive self-adjoint contraction
and preserves the full Gauss space. Fix u>=0 and integer s>=0 and define

\[
B_{p,u,\beta}=e^{-u\beta D_p/2},\qquad
\boxed{O_{p,e,\beta}(u,s)=B_{p,u,\beta}K_{e,\beta}^{s}B_{p,u,\beta}.}
\tag{2.1}
\]

This is a positive contraction, constructed from the actual original
magnetic face and temporal link factor. When B_{pe} is nonzero they share
an original link and do not commute. These are probes in the A Hilbert
space, not unchanged coordinate multipliers transported from G.

For all sufficiently large beta at fixed L, let Omega_beta be the true
normalized Perron vector and Psi_beta the normalized first nonvacuum
physical eigenvector, chosen with the phase specified below. SK1/SK2
implies that this eigenvalue is simple for sufficiently large beta:
the lowest spatial sine mode is unique; its invariant Hermite excitation
of degree two is a unique scalar; the next physical eigenvalue is strictly
smaller at every fixed L. Hence

\[
\langle\Omega_\beta,\Psi_\beta\rangle=0
\]

exactly. This is a mathematical counterexample state, not an algorithm
that constructs an unknown eigenvector from local measurements.

## 3. Complete fixed-graph limit and the low physical mode

Let B be the oriented face-edge incidence matrix and C=BB^T. Its complete
eigenbasis is the Dirichlet sine basis phi_jk, with

\[
\mu_{jk}=4\sin^2\frac{j\pi}{2\ell}+4\sin^2\frac{k\pi}{2\ell},
\quad\epsilon_{jk}=2\operatorname{arsinh}(\sqrt{\mu_{jk}}/2).
\]

Use orthonormal cycle coordinates q, so the linearized face curvature is
x=C^(1/2)q, and diagonalize C. In these coordinates the actual cold
Perron precision is

\[
S_j=\tfrac12\sqrt{\mu_j(\mu_j+4)},\qquad
\Omega(q)=\mathrm{const.}\exp[-\tfrac12\sum_j S_j|q_j|^2].
\]

Each mode q_j has three adjoint colors, and the full simultaneous SO(3)
invariant space is retained. Write j=0 for (1,1). The first physical
excitation is

\[
\boxed{\Psi(q)=\sqrt{\frac23}
       (S_0|q_0|^2-\tfrac32)\Omega(q),}
\qquad T\Psi/\lambda_0=e^{-2\epsilon_0}\Psi.
\tag{3.1}
\]

Normalization and orthogonality follow from the three-dimensional
Gaussian moments, or the alpha=1/2 Laguerre orthogonality. This vector
is a scalar, not a discarded color-vector mode. Completeness and the
identification of the actual first eigenvalue are inherited from SK1.

For a face p and edge e, define their full mode vectors

\[
b_j=\sqrt{\mu_j}\,\phi_j(p),\qquad
a_j=(B^T\phi_j)_e/\sqrt{\mu_j}.
\]

Then b dot a=B_pe in {0,1,-1}. All other modes stay in the calculation.
Set

\[
v_b=\tfrac12\sum_j b_j^2/S_j,\quad
v_a=\tfrac12\sum_j S_j a_j^2,\quad d=B_{pe}.
\tag{3.2}
\]

The original probe has the strong cold limit

\[
O_{p,e}(u,s)=e^{-u|b\cdot q|^2/4}
\exp[\tfrac{s}{2}\sum_{\alpha=1}^3(a\cdot\partial_{q_\alpha})^2]
e^{-u|b\cdot q|^2/4}.
\tag{3.3}
\]

The derivation of this partial-kinetic limit, not automatic from full
A convergence, is given in section 6 below.

## 4. Exact mixed bridge computation

One color of the K factor sends q to q+a xi, where xi is a real Gaussian
of variance s. In the vacuum matrix element use the center
h=q+a xi/2. The full exponent separates EXACTLY into

\[
-\tfrac12h^T(2S+u bb^T)h
-\tfrac12\xi^2[s^{-1}+v_a+ud^2/4].
\tag{4.1}
\]

Thus all other modes and the shared original-edge coupling have already
been integrated, without replacing them by independent Wilson faces.
The vacuum answer is

\[
\boxed{F_0:=\langle\Omega,O_{p,e}(u,s)\Omega\rangle
=[(1+u v_b)(1+s v_a+su d^2/4)]^{-3/2}.}
\tag{4.2}
\]

The formulas at s=0 are understood by continuity. Put

\[
\zeta=\frac{u b_0^2/(2S_0)}{1+u v_b},\qquad
\eta=\frac{sS_0a_0^2/2}{1+s v_a+su d^2/4}.
\tag{4.3}
\]

Under the normalized joint Gaussian in (4.1), each color of
Z=sqrt(2S_0)q_0 and Z'=sqrt(2S_0)(q_0+a_0 xi) has variance
1-zeta+eta, and their covariance is 1-zeta-eta. Different colors are
independent. Wick's identity for the two quadratic scalar insertions gives

\[
\boxed{\frac{\langle\Psi,O_{p,e}(u,s)\Psi\rangle}{F_0}
=(1-\zeta-\eta)^2+\tfrac32(\eta-\zeta)^2.}
\tag{4.4}
\]

Indeed E[(|Z|^2-3)(|Z'|^2-3)]/6 equals the squared cross-covariance
plus (3/2) times the product of the two marginal variance deficits.
The marginal variance may increase; setting it equal to the vacuum
variance would give a wrong formula.

For z=zeta+eta, positivity and (4.4) imply

\[
\left|\frac{\langle\Psi,O\Psi\rangle}{F_0}-1\right|
\le2z+\tfrac52z^2.
\tag{4.5}
\]

There is no rare-denominator problem: mu_j<=8 implies v_b<=1 and
v_a<=sqrt(6), because sum_j a_j^2 is the diagonal of the orthogonal
cycle projector and is at most one. Consequently

\[
F_0\ge[(1+u)(1+s\sqrt6+su/4)]^{-3/2}>0.
\tag{4.6}
\]

## 5. Every original location becomes insensitive at a quantified scale

The lowest sine vector is

\[
\phi_0(i,j)=\frac2\ell\sin\frac{\pi i}\ell\sin\frac{\pi j}\ell,
\quad \mu_0=8\sin^2\frac\pi{2\ell}.
\]

Thus |phi_0(p)|<=2/ell. At an interior edge B^T phi is a difference
of neighboring sine entries. At a boundary edge it is the adjacent
entry. The addition formula for sine in both cases gives

\[
|a_0(e)|\le\sqrt2/\ell.
\tag{5.1}
\]

Also sqrt(mu_0)<=sqrt2 pi/ell and mu_0<=4. Hence

\[
\frac{b_0^2}{S_0}=\frac{\mu_0\phi_0(p)^2}{S_0}
\le\frac{4\pi\sqrt2}{\ell^3},\qquad
S_0 a_0^2\le\frac{4\pi}{\ell^3}.
\tag{5.2}
\]

Equations (4.3) and (5.2) yield, for every original face p and edge e,

\[
\boxed{z\le Z_\ell(u,s):=\frac{2\pi(\sqrt2u+s)}{\ell^3}.}
\tag{5.3}
\]

In particular, for fixed u_max,s_max, ALL probes (2.1) in that parameter
range have vacuum-relative expectation error at most
2Z_ell+(5/2)Z_ell^2 in the cold limit, uniformly over their locations.
This is O(ell^(-3)), including adjacent p,e with a genuine magnetic/
kinetic interaction. The absence of a denominator loss follows from
(4.6), not from dropping the normalizer.

For reference, the spatial energy difference itself is exactly

\[
\lim_{\beta\to\infty}\beta
[\langle\Psi_\beta,D_p\Psi_\beta\rangle
-\langle\Omega_\beta,D_p\Omega_\beta\rangle]
=b_0^2/S_0\le4\pi\sqrt2/\ell^3.
\tag{5.4}
\]

The corresponding formal cold quadratic electric difference is
2S_0a_0^2<=8pi/ell^3. We do NOT use an unproved unbounded-Casimir
graph-norm convergence to assert that formula for actual eigenvectors;
the actual bounded mixed probes (2.1) are the theorem.

## 6. Actual compact-group passage for the extra observables

Every statement in this section is for a fixed L. Use SK1/SK2's
logarithmic Haar isometry into the fixed Euclidean physical L2 space and
extend functions by zero outside its expanding logarithmic chart. An
embedded compact-group operator is extended by zero on the orthogonal
complement of that chart; the chart projections converge strongly to I.
SK1/SK2 gives full A_beta operator-norm convergence in this embedding,
and convergence of the isolated normalized ground and first
physical eigenvectors to Omega and Psi. It also supplies a uniform
Gaussian kernel majorant at fixed L. The latter gives
|Psi_beta(x)|+|Omega_beta(x)|<=C_L exp(-c_L|x|^2), using the eigen-equation,
Cauchy--Schwarz and the fixed positive limits of both eigenvalues.
Constants here may depend badly on L. Since beta D_p<=|x_p|^2/2 in
actual planar face coordinates, dominated convergence pays (5.4).

Multiplication by B_{p,u,beta} is a contraction and converges strongly
to exp(-u|x_p|^2/4), by bounded pointwise convergence on the logarithmic
chart, first on compact functions and then by density.

For the partial kinetic factor, act on a smooth compactly supported
physical function in this chart. The original convolution inserts one
increment h into original edge e. After exact tree regauging, the face
coordinates are a smooth word map Phi_e(h,z). At the all-identity field,

\[
\sqrt\beta\log\Phi_e(e^{\xi/\sqrt\beta},e^{x/\sqrt\beta})
=x+(B_e\otimes I_3)\xi+O_{L,R}(\beta^{-1/2})
\]

uniformly when x and xi are in fixed compact sets. The derivative is the
original signed face-edge incidence; regauging cannot remove a face or
its shared edge. The normalized actual Wilson increment, including Haar,
converges in L1 to the standard three-dimensional Gaussian; the global
one-link Gaussian tail bound is the same one proved in SK1.

These facts prove weak convergence of the partial K_e on a compact core
to Gaussian translation with covariance B_e B_e^T. Applying the same
argument to K_e^2 (two actual independent convolution increments on
THAT link) gives, for a fixed compact-core vector f,
\(\|K_{e,\beta}f\|^2=\langle f,K_{e,\beta}^{2}f\rangle
\to\langle f,K_e^{2}f\rangle=\|K_ef\|^2\), with all operators
under the stated embedding. Weak plus norm
convergence gives strong convergence. Contraction and density extend it
to the full physical L2 space. For fixed integer s, powers converge
strongly. This is an exact property of one convolution factor; the
original Wilson plaquettes are never independently resampled.

Changing x=C^(1/2)q proves (3.3). Strong convergence of these uniformly
bounded operators and norm convergence of the two actual eigenvectors
now proves all mixed expectation limits (4.2)--(4.4). No norm convergence
of the single K_e on the whole unlocalized space is asserted.

The same passage is uniform for u in a fixed compact interval: the
magnetic multiplier converges uniformly in u on each compact x support;
contraction and density control the tails uniformly. There are only
finitely many integers s in the stated bounded range and finitely many
original p,e at each fixed L. This justifies the uniform-parameter
reading of section 5, still with beta sent to infinity before L grows.

## 7. The complete time response still distinguishes the states

For each fixed L and integer N,

\[
\lim_{\beta\to\infty}
\frac{\langle\Psi_\beta,A_\beta^N\Psi_\beta\rangle}{\lambda_0(\beta)^N}
=e^{-2N\epsilon_0}.
\]

Since Psi_beta is exactly orthogonal to the true vacuum, its full
vacuum-deflation ratio is exactly (lambda_0/lambda_1)^N. Therefore,
if N_L/ell -> tau>0,

\[
\boxed{\lim_{L\to\infty}\lim_{\beta\to\infty}q_{\rm defl}
=e^{2\pi\sqrt2\tau}>1,}
\tag{7.1}
\]

whereas every mixed local probe above agrees with vacuum to O(ell^-3).
The true complete physical nonvacuum ratio at that time tends to
e^(-2pi sqrt2 tau). The failure is in choosing a deflation direction.

With a hypothetical physical mesh a=ell_phys/ell, this first excitation
has sequential physical energy tending to 2pi sqrt2/ell_phys. Thus it
is a bona fide bounded-energy excitation of this finite-box cold family,
unlike the unadmitted R2 phase counterexample. This does not put it on
the prescribed simultaneous Wilson beta(a) path, nor turn the planar
disk into the target three-dimensional spatial torus.

Local comparison at fixed accuracy, even with mixed magnetic/temporal
tests at every location, does not uniquely identify the vacuum. An
acceptance theorem must pay accumulation, a complete source space or an
actual global temporal estimate. This is not a proof that any physical
mass vanishes. The same local-insensitivity mechanism occurs in massive
Gaussian theories with delocalized finite-energy excitations.

## 8. Primary retrieval and novelty scope

After the TT2 trigger, Odake, arXiv:2008.10756v2, sections 2 and 3.1--3.2,
equations (8)--(19) and the eigenfunction derivation (25)--(33), were read.
They supply the radial Hermite/Laguerre mechanism and normalization.
The three-color Wick calculation, the actual original p/e incidence,
the mixed-probe formula, and compact partial-K passage are proved here.
The oscillator spectrum and original fixed-graph HS limit are inherited
from ETD38 SK1/SK2, not recounted. The exact source formulas are not
attributed to the primary paper as Wilson results.

This is ONE linked returned obstruction, including its state admission
and mixed-probe repair. The pure kinetic corollary and separate Gaussian
algebra checks count zero.
