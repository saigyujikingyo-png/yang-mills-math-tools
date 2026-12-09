# NG — original Wilson Gaussian error at growing size, and a positive geometric repair

**Status: PROVED-DRAFT.** Base `09b434494a4fb1aa8c26fca410f9e54113dd3ead`.
Three linked returns, NG1–NG3; no claim to five new returns. Exact star
factorization, standard affinity tensorization, source-norm consequences,
controls and executable checks are not separately counted.

Main gate: **P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING — OPEN**.
This packet pays a specific joint-size ultraviolet comparison and identifies
its failure for two natural Gaussian representations. It neither constructs
the actual vacuum nor establishes non-vacuum contraction.

## 1. Actual-law contract

Let the input be a finite four-dimensional SU(2) Wilson lattice, with all
original plaquettes and their original nonnegative couplings at most beta.
Fixed Wilson signs, or the original common positive discrete-label prior,
may be retained. A nonnegative integrable source may depend on the retained
variables below. It must not depend on a private link. In particular,
source-free slab interiors with arbitrary endpoint sources are allowed.
This is an actual Wilson path/Gibbs law; it is not an assertion about arbitrary
low-energy wavefunction-weighted one-slice laws.

Choose r original links P so that each plaquette contains at most one of them.
Condition on every other link and label, denoted z. Each original link e in P
then has precisely the continuous conditional law

\[
 p_{H_e}(du)=F_0(h_e)^{-1}e^{u\cdot H_e}\,du_{S^3},\qquad
 H_e=\sum_{p\ni e}\beta_p v_{p,e},\quad h_e=|H_e|\le6\beta,
 \quad F_0(h)=2I_1(h)/h.
\]

The private links are independent **conditional on z**. Their exterior is
fully interacting and has its actual marginal. This is the exact ETD27-R2
mechanism, reused, not a new theorem or an independence approximation.

There is a positive-density choice on an ordinary torus. Select all direction-0
links based at x with x1+x2+x3 even, when the three transverse periods are even.
A 0j face has exactly one private link; every other face has none. There are
r=V/2 private links, each with six incident faces. For a slab, take an interior
subset. The calculations below depend only on r and h<=6beta, not on lattice
size, geometry, or an occupation theorem. In d lattice dimensions replace6
by2(d−1).

For h>0 write u=cos(theta) v+sin(theta) n, where v=H/h and n lies on the unit
sphere in v-perp. The two radial charts below are intrinsic relative to v;
no choice of tangent orthonormal frame affects them. At h=0 fix any measurable
axis. Every scalar estimate remains valid; the final integrated factors depend
only on h. Thus any ambiguity at h=0 has no effect on the integrated kernel.

Define affinity and total variation by

\[
 \mathcal A(P,Q)=\int\sqrt{dP\,dQ},\qquad
 H^2(P,Q)=2(1-\mathcal A(P,Q)),\qquad
 \|P-Q\|_{TV}=\tfrac12\int|dP-dQ|.
\]

The inequalities used are
`1−A <= TV <= sqrt(1−A²)`. Their elementary proofs follow by bounding
min(p,q) by sqrt(pq), and applying Cauchy–Schwarz to
`(sqrt(p)−sqrt(q))(sqrt(p)+sqrt(q))`.

## 2. NG1 — variance calibration cannot remove the geodesic quartic defect

### 2.1 Precisely specified Gaussian family

In the exponential chart y=theta n, |y|<pi, the actual Lebesgue density is

\[
 p_h^{g}(y)=Z_g(h)^{-1}e^{h(\cos|y|-1)}
             \left(\frac{\sin|y|}{|y|}\right)^2.
\]

The reference family consists of **centered isotropic truncated Gaussians**

\[
 q^g_\kappa(y)=Z^g_Q(\kappa)^{-1}e^{-\kappa|y|^2/2},
 \qquad |y|<\pi,\quad \kappa\ge0.
\]

The reference precision may be optimized separately at each actual exterior
and each private link. No claim is made about arbitrary Gaussian correlations,
arbitrary anisotropic covariance, or arbitrary nonlinear transports.
Let `a_g(h)=sup_(kappa>=0) A(p_h^g,q_kappa^g)`.

### 2.2 Normalized expansion and optimization

Set x=sqrt(h)y and t=|x|². For the standard three-dimensional normal law phi,

\[
 \log(p_h^g/\phi)=h^{-1}L_1(t)+O_{\mathrm{weighted}}(h^{-2}),
 \qquad L_1(t)=\frac{t^2-8t+9}{24}.
\]

Here the normalized first polynomial comes from the Wilson cosine, the Haar
Jacobian and the Bessel normalizer, respectively. Specifically,
`h(cos(|x|/sqrt(h))−1)+t/2=t²/(24h)+O(t³/h²)`,
`2log sinc(|x|/sqrt(h))=−t/(3h)+O(t²/h²)`, and the normalization contributes
`3/(8h)+O(h^-2)`.
For `t~chi²_3`, exact moments give

\[
 E_\phi L_1=0,\quad E_\phi L_1^2=\tfrac14,
 \quad E_\phi[L_1(t)(t-3)]=\tfrac12,\quad E_\phi(t-3)^2=6.
\]

Consequently the uncalibrated precision kappa=h has
`1−A=1/(32h²)+O(h^-3)`.
If kappa=h+alpha, the first Gaussian log correction is
`−alpha(t−3)/(2h)`. The best quadratic projection is alpha=−1/6,
and the remaining polynomial is

\[
 L_\perp(t)=\frac{t^2-10t+15}{24},\qquad E_\phi L_\perp^2=\frac5{24}.
\]

Thus the optimized asymptotics are

\[
 \boxed{\kappa_g(h)=h-\frac16+O(h^{-1}),\qquad
 1-a_g(h)=\frac5{192h^2}+O(h^{-3}).}
\tag{NG1.1}
\]

The coefficient is a squared nonzero fourth-order Gaussian component; matching
variance does not remove it.

### 2.3 Why the expansion is an affinity theorem, including the optimum

The weighted remainder above is justified for square-root densities in L²,
not just pointwise near the origin. Split at |x|=h^(1/24). On the inner region,
the cosine, log-sinc and exponential Taylor remainders are bounded by explicit
fixed polynomials times the required power of h^-1. Their Gaussian L² moments
are finite. On the complement use
`1−cos(theta)>=2theta²/pi²`, `sinc²(theta)<=1`, and the normalization lower
bound obtained by integrating theta<=h^-1/2. They bound the true and Gaussian
tails by `C exp(−c h^(1/12))`, including the chart boundary. The same argument
works after differentiating the precision parameter on compact intervals.
It gives

`||sqrt(p_h/phi)−1−L_1/(2h)||_(L²(phi))=O(h^-2)`.

For normalized densities, a first square-root difference L/(2h) yields
`1−A=E L²/(8h²)+O(h^-3)`.

It remains to justify optimizing over all kappa, rather than only a guessed
local interval. At h→infinity, kappa/h bounded away from1 has a limiting
Gaussian affinity strictly below1. If kappa/h tends to0 or infinity, elementary
radial Gaussian integral bounds force the affinity to0. The candidate
kappa=h−1/6 has distance O(h^-1), so a maximizing sequence must have kappa/h→1.
The triangle inequality for Hellinger distance, compared with kappa=h, and
the nondegenerate Gaussian covariance metric then force kappa−h=O(1).
For completeness, the metric bound used here is explicit. On either fixed
ball,

`A(q_kappa,q_kappa0)=Z_Q((kappa+kappa0)/2)/sqrt(Z_Q(kappa)Z_Q(kappa0))`.

When both precisions are comparable with h, the omitted Gaussian tails are
exponentially small and this equals
`[2sqrt(kappa*kappa0)/(kappa+kappa0)]^(3/2)+O(exp(−c h))`.
Its squared Hellinger distance is bounded below by a constant times
`((kappa−kappa0)/h)^2` locally. In that range the preceding expansion is
uniform in alpha. Minimizing its strict quadratic form gives alpha→−1/6. The affinity stationarity equation
is equality of the r² means under q and the geometric-mean density sqrt(pq).
For the log affinity, the exact second derivative in kappa is
`Var_mix(|y|²)/16−Var_q(|y|²)/8=−3/(8h²)+O(h^-3)`
in this range. Expansion of the stationary equation therefore gives the
displayed O(h^-1) correction and uniqueness for all
sufficiently large h. This also pays the remainder of the optimized value.

For h in any compact interval, kappa→infinity has affinity→0 uniformly.
For finite kappa, equality of p and q is impossible: the actual density
vanishes at the chart boundary, whereas the Gaussian has a positive continuous
boundary limit. Compactness and continuity imply `a_g(h)<1` uniformly on any
compact h interval. Combining with (NG1.1) proves that a universal constant
`c_g>0` exists such that

\[
 \boxed{1-a_g(h)\ge\frac{c_g}{(1+h)^2}\quad(h\ge0).}
\tag{NG1.2}
\]

The compactness constant is **not numerically certified here**. Equation
(NG1.2) is an analytic existence bound, while (NG1.1) gives the sharp asymptotic
coefficient. We do not report a computed all-h optimal constant.

### 2.4 Actual joint consequence

Write the actual disintegration as
`mu(dz,du)=mu_Z(dz) product_e p_(h_e)(du_e)`. Allow a candidate with any retained
marginal nu, but conditionally independent geodesic Gaussian private variables
with any nonnegative precisions kappa_e(z). The exact affinity formula and
Cauchy–Schwarz for the retained marginals give

\[
 \mathcal A(\mu,\nu_G)
 =\int\sqrt{d\mu_Z\,d\nu}\prod_e
    \mathcal A(p_{h_e},q_{\kappa_e})
 \le\exp\!\left[-\frac{c_g r}{(1+6\beta)^2}\right].
\tag{NG1.3}
\]

There is no exterior independence, large-h occupation, RP, or inherited
ETD11 tail in this estimate. On r=V/2 and beta=O(log V), this specified
conditional-Gaussian approximation has affinity tending to0 and TV tending
to1. This is a failure of this **global law comparison**, not a theorem that
all useful local observables or actual spectra are poorly approximated.

## 3. NG2 — changing coordinates improves the power, but leaves a geometric defect

The preceding exponent is not a coordinate-invariant obstruction. Use the
chord chart

\[
 y=2\sin(\theta/2)n,\quad |y|<2,\qquad
 p_h^c(y)=Z_c(h)^{-1}e^{-h|y|^2/2}J(y),\quad
 J(y)=\sqrt{1-|y|^2/4}.
\tag{NG2.1}
\]

This identity is exact. Indeed, `cos(theta)=1−|y|²/2` and
`sin²(theta)dtheta=|y|² sqrt(1−|y|²/4)d|y|`.
The Wilson exponential is now exactly quadratic. The non-Gaussian factor is
entirely the actual Haar volume element. Take the same radial Gaussian family,
now on the ball B2, and let a_c(h) be its best affinity.

After x=sqrt(h)y, t=|x|²,

\[
 \log J(x/\sqrt h)=-\frac{t}{8h}-\frac{t^2}{64h^2}+O(t^3h^{-3}).
\]

The first term can be removed by precision kappa=h+1/4. Its second-order
residual after normalization is `−(t²−15)/(64h²)`. Allowing a further precision
shift b/h removes its projection onto t−3, with b=5/16. Hence

\[
 \boxed{\kappa_c(h)=h+\frac14+\frac5{16h}+O(h^{-2}),\qquad
 1-a_c(h)=\frac{15}{4096h^4}+O(h^{-5}).}
\tag{NG2.2}
\]

The remaining polynomial is `−(t²−10t+15)/64`; its squared Gaussian norm is
15/512. The L² expansion and tail proof are as in section2.3, with the simpler
bound `J<=1`; the chart boundary contributes exponentially small probability.
Optimization is justified by comparison with kappa=h+1/4: Hellinger distance
O(h^-2) forces `kappa−h−1/4=O(h^-1)`, after which the scalar strictly convex
quadratic form and the stationary equation give (NG2.2).
Compactness at bounded h yields a universal, not numerically certified,
constant c_c>0 with

\[
 1-a_c(h)\ge\frac{c_c}{(1+h)^4},\qquad
 \boxed{\mathcal A(\mu,\nu_{G,c})
 \le\exp\!\left[-\frac{c_c r}{(1+6\beta)^4}\right].}
\tag{NG2.3}
\]

Thus this legitimate chart and optimal variance correction improve the local
power from2 to4, but still fail on the logarithmic-coupling growing-volume
path. It would be false to infer a universal Gaussian or coordinate no-go
from either (NG1.3) or (NG2.3). An unrestricted transport could encode the exact
law, and correlated conditional Gaussian families were not analyzed here.

## 4. NG3 — positive rational Haar dressing pays the total size explicitly

### 4.1 Constructive approximation including the chart boundary

The residual J is nonanalytic at the edge of B2. A formal fixed-order Taylor
series does not supply a joint-volume error; increasing its order without
paying constants and tails would repeat the original problem.
We use Newman's constructive rational approximation. For integer n>=5, put

\[
 \alpha=e^{-1/\sqrt n},\quad P_n(x)=\prod_{j=1}^{n-1}(x+\alpha^j),\quad
 R_n(x)=x\frac{P_n(x)-P_n(-x)}{P_n(x)+P_n(-x)},\quad
 \delta_n=3e^{-\sqrt n}.
\]

Newman's upper theorem proves `||R_n−|x|||_infinity<=delta_n` on [−1,1].
Also R_n is even and nonnegative. For x>0,
`|P_n(−x)|<P_n(x)`, so its denominator is positive; x=0 is immediate.
Since the numerator and denominator are even polynomials, the composition
`R_n(sqrt(s))` is a rational function of s, with no square-root operation in
its symbolic representation. Its degree is at most n (a deliberately loose
bound).

Define

\[
 J_n(y)=R_n\!\left(\sqrt{1-|y|^2/4}\right)+\delta_n.
\]

Then, on the **entire closed ball**, including |y|=2,

\[
 \boxed{0\le J(y)\le J_n(y)\le J(y)+2\delta_n.}
\tag{NG3.1}
\]

This is a positive Gaussian-times-rational representation, not a Gaussian.
The coefficients are explicit real numbers involving exp(−1/sqrt(n)); the
floating checker is not an interval certificate for them.

### 4.2 Uniform local normalization, including h=0

Let gamma_h be the radial truncated Gaussian proportional to exp(−h|y|²/2)
on B2. Both J and the exponential tilt are decreasing functions of radius.
The monotone likelihood-ratio property therefore gives

\[
 E_{\gamma_h}J\ge E_{\gamma_0}J
 =3\int_0^1 t^2\sqrt{1-t^2}\,dt=\frac{3\pi}{16}.
\tag{NG3.2}
\]

One may prove monotonicity directly by differentiation:
`d E_gamma_h J/dh=−Cov_gamma_h(J,|y|²)/2>=0`.
The covariance has the required sign by the independent-copy identity for
two oppositely monotone functions. No asymptotics or large-h restriction
are used.

Write `Z_h=integral exp(−h|y|²/2)J(y)dy` and replace J by J_n to define Z_(h,n).
Equations (NG3.1–2) imply

\[
 \boxed{1\le Z_{h,n}/Z_h\le1+u_n,
 \qquad u_n=\frac{32\delta_n}{3\pi}=\frac{32}{\pi}e^{-\sqrt n}.}
\tag{NG3.3}
\]

This fixes the potential small-normalizer problem at every exterior, including
h=0 and poorly aligned staples.

### 4.3 The retained marginal need not be known or held fixed

Apply the chord change of variables to the original joint law. Its
unnormalized weight has the exact form

`w(z) product_e [ exp(−h_e(z)|y_e|²/2) J(y_e) ]`,

with all factors exp(h_e), Haar constants, labels and other Wilson faces
absorbed **without approximation** into w(z). Change only J to J_n. The new
weight is nonnegative, and its conditional private-link integral is between1
and `(1+u_n)^r` times the old one. This construction keeps the actual exterior
interaction expression; its new exterior marginal is allowed to change.
For the total partition functions and normalized joint laws,

\[
 1\le Z_n/Z\le(1+u_n)^r,
 \qquad
 \boxed{\mathcal A(\mu,\mu_n)\ge(1+u_n)^{-r/2}
 \ge1-\frac{r u_n}{2}.}
\tag{NG3.4}
\]

To prove the affinity bound, the unnormalized pointwise weight satisfies
w_n>=w, so `integral sqrt(w w_n)>=integral w=Z`.
Divide by sqrt(Z Z_n). The final elementary inequality is
`(1+u)^(-r/2)>=1−ru/2`.
For r>=1 and epsilon in(0,1), it is enough for `1−A<=epsilon` to take

\[
 \boxed{n\ge\max\!\left\{5,
  \left\lceil\log^2\!\frac{16r}{\pi\epsilon}\right\rceil\right\}.}
\tag{NG3.5}
\]

The construction is uniform in beta, r, and the actual exterior. In particular
it has a paid joint-volume limit where fixed-order Gaussian replacements
fail. This is a representation-degree bound, not a total computation bound.
It neither reduces the number of variables nor calculates the remaining
many-body exterior integral. Coefficient evaluation, numerical conditioning,
source discovery and efficient integration are not declared free.

### 4.4 Source-uniform slab kernel consequence; zero additional event

Let K be the actual source-free-interior Wilson slab kernel with fixed
endpoint link configurations. Choose the private links strictly in its
interior. Integrating them first in the preceding nonnegative weights gives

\[
 \boxed{K\le K_n\le(1+u_n)^r K}
\tag{NG3.6}
\]

pointwise at every endpoint. All other original links/faces are still
integrated exactly in this statement. Gauss averaging preserves the
inequalities. One can select a reflection-symmetric private set or replace
K_n by `(K_n+K_n^*)/2`; the same bound then holds for a symmetric kernel.
An arbitrary interior source depending on a private link is **not allowed**:
J_n/J is unbounded at the chart boundary, so the integrated bound is not a
uniform pointwise Radon–Nikodym bound.

For a bounded nonnegative symmetric K and `d_n=(1+u_n)^r−1`, positivity gives
`|(K_n−K)f|<=d_n K|f|`. Therefore

\[
 \boxed{\|K_n-K\|\le d_n\|K\|.}
\tag{NG3.7}
\]

For the ordinary untwisted Wilson physical transfer block K=A^N (or another
explicitly identified block with the same positivity property), the denominator is the original
`||K||=lambda_0(A)^N`. Hence every endpoint-source superposition is covered;
no dimension factor or microscopic N-fold error sum enters this **direct
block** comparison. Gauge and center covariance are retained by the integrated
h-only factors, so restrictions to the full Gauss physical space and required
center sectors inherit this bound. The approximation has a nonnegative
coordinate kernel; it is not asserted to be positive semidefinite as an
operator merely from this property.

For a desired relative block error epsilon in(0,1), it suffices to choose

\[
 n\ge\max\!\left\{5,
 \left\lceil\log^2\!\frac{32r}{\pi\log(1+\epsilon)}\right\rceil\right\}.
\tag{NG3.8}
\]

Indeed `r u_n<=log(1+epsilon)` and `(1+u_n)^r<=exp(r u_n)`.
Again, this does not compute K_n's centered spectral norm. The exact F0
integration from ETD27 already avoids approximation at the private stars.
The new point here is the explicit total-size price of a positive
Gaussian-based geometric representation; it is not a replacement for the
unpaid collective dynamics or a new exact-star identity.

## 5. Mandatory countercontrols and limits

**U(1).** The same local obstruction exists for a circular Wilson star.
With the geodesic chart and optimal radial variance,
`1−a_g,U1=1/(192h²)+O(h^-3)`. With the chord chart and optimal precision,
`1−a_c,U1=3/(4096h^4)+O(h^-5)`. The residuals are the fourth Hermite polynomial,
respectively divided by24 and64; their exact Gaussian norms are checked.
The U(1) chord Jacobian is inverse-square-root rather than square-root, so
NG3 is not asserted unchanged for that chart. NG1/NG2 are ultraviolet
compact-group comparison phenomena and do not distinguish confinement.

**Gaussian theory.** In a genuinely Gaussian Euclidean model, matching the
exact conditional Gaussian gives affinity1 for every number of sites,
regardless of whether the physical dispersion is massive or massless.
Small non-Gaussian one-link errors and their product accumulation therefore
cannot supply a Yang–Mills mass mechanism.

**Source law.** Exact conditional independence requires all sources to be
exterior to P. Actual low-energy vector insertions inside P are a separate
admission problem. The slab operator consequence covers arbitrary endpoint
sources through norm domination, but it does not place an arbitrary trial
wavefunction in a correct low-energy subspace.

**Topology and non-Abelian structure.** No twist, center label, original
plaquette or angular sector is deleted. The local calculation uses S3 radial
geometry, not collective noncommuting holonomy dynamics. It therefore produces
no infrared mass scale, no vacuum fidelity theorem and no spatial extension.
The compactness constants c_g,c_c are not effective finite-beta certificates;
the NG3 error and degree formulas are explicit analytic estimates. All
numerical values in checks.json are diagnostics, not validated intervals.

## 6. Verification and provenance

`checks.py` performs exact rational Gaussian moments, exact original four-torus
private-link incidence checks, 60-decimal quadrature and scalar precision
optimization, and ordinary floating quadrature of the positive rational
repair. It samples no interacting Wilson Gibbs configuration. Logs and JSON
are retained. Symbolic moments and geometry are exact finite checks; they
are not a complete formal proof.

Sources and precisely read portions are in SOURCES.md. Newman's original
upper proof was read on scanned pages11–12; Ouimet's circular expansion was
read through its complete Theorem1 proof. The SU(2) coefficients, optimal
precision analysis, actual conditional-law bounds and normalized block
comparison are derived here. No external independent model/human audit,
Lean run or target four-dimensional spectral certificate is claimed.
