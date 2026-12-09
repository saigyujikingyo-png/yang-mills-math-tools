# JC1 — an actual Wilson seed loses its global Gaussian norm limit

Status **PROVED-DRAFT**. Pinned baseline `09b434494a4fb1aa8c26fca410f9e54113dd3ead`.
Scope: an original filled planar disk with free boundary and M faces, all
original SU(2) links and Wilson magnetic faces. The statement concerns the
normalized magnetic seed used in CBDV-DV2; it is neither a full four-dimensional
Gibbs marginal nor a theorem about the full transfer spectral gap.

## 1. Exact actual law and the fixed-graph proof step

The successive planar tree/row Haar change used in inherited SK2 sends the
original link measure to product face Haar measure after redundant gauge
variables are integrated. Each original face remains present. Thus, for
`M_beta=exp[-beta sum_p(1-Re U_p)/2]`, the physical seed

\[
h_{\beta,M}=M_\beta1/\|M_\beta1\|
\]

has squared density equal to the product of M copies of

\[
dP_\beta(U)=\frac{e^{\beta\operatorname{Re}U}}{F_0(\beta)}dU,
\qquad F_0(\beta)=2I_1(\beta)/\beta.
\tag{1}
\]

This product law is obtained by exact integration on this geometry. It is
not assumed for the full transfer kernel, whose shared-edge kinetic
covariance is non-diagonal even on this planar disk.

Use the principal logarithmic chart `U=exp(x/sqrt(beta))`, `|x|<pi sqrt(beta)`.
Its Haar density relative to dx is
`J_beta(x)=beta^(-3/2)(2 pi²)^(-1)(sin theta/theta)²`,
with theta=|x|/sqrt(beta).
Let p_beta be the resulting Lebesgue probability density, extended by zero
outside that ball, and let gamma be the standard N(0,I_3) probability density.
The actual unitary Haar chart sends h_beta to sqrt(p_beta) on the chart ball.
After zero extension this is an isometric embedding into L²(R³); the
limiting seed sqrt(gamma) is a Euclidean reference vector, not an unweighted
Haar wavefunction or a function supported on that ball.

## 2. Normalized square-root expansion, with compact tails paid

Put z=|x|² and epsilon=1/beta. The logarithmic density expansion is

\[
\log\frac{p_\beta(x)}{\gamma(x)}
=\epsilon f(z)+\epsilon^2 g(z)+O(\epsilon^3(1+z^4)),
\tag{2}
\]

locally, where

\[
f(z)=z^2/24-z/3+3/8,
\qquad g(z)=-z^3/720-z^2/90+3/16.
\tag{3}
\]

The constants are part of the true normalization. Indeed Taylor expansion
of the exact Haar integral gives

\[
F_0(\beta)=\sqrt{2/\pi}\,e^\beta\beta^{-3/2}
(1-3/(8\beta)-15/(128\beta^2)+O(\beta^{-3})).
\]

One may check this against DLMF 10.40.1; the proof does not use a formal
uncontrolled exponential of a positive quartic polynomial.

Here is the necessary tail argument. For 0<=theta<=pi,
`1-cos(theta)>=2 theta²/pi²`, and the Haar sinc factor is bounded above.
The exact normalizer has a positive beta-uniform lower bound after the
displayed scaling, by integrating over |x|<=1. Consequently

\[
p_\beta(x)\le C e^{-2|x|^2/\pi^2}\quad(\beta\ge1).
\tag{4}
\]

Split at |x|=beta^(1/12). On the inside, the Taylor remainders of cos and
log(sinc) are bounded by the displayed polynomials, while epsilon z² tends
uniformly to zero. Exponentiating the finite Taylor expansion there and
integrating polynomial remainders against gamma gives the asserted orders.
On the outside, (4) and Gaussian polynomial tails are smaller than every
power of beta. This proves, in the actual L²(dx) norm,

\[
\sqrt{p_\beta}
=\sqrt\gamma+\frac{\epsilon}{2}f\sqrt\gamma
+O_{L^2}(\epsilon^2).
\tag{5}
\]

The same split proves any specified finite higher order if needed. Do not
replace (5) by a global L²(gamma) expansion of p_beta/gamma: that stronger
assertion can fail due to the compact distribution's comparatively heavy
far chart tails. Square roots, normalization, and tail regions are essential.

For z distributed as chi²_3, E[z^k]=(2k+1)!!. Exact polynomial integration gives

\[
E_\gamma f=0,\qquad E_\gamma f^2=1/4.
\]

Since both square roots have norm one, (5) proves the affinity expansion

\[
\boxed{a_\beta:=\int\sqrt{p_\beta\gamma}
=1-\frac1{32\beta^2}+O(\beta^{-3}).}
\tag{6}
\]

## 3. Growing original geometry and exact threshold

Tensorization is exact for this seed, so its overlap and squared overlap
with the complete Gaussian seed are a_beta^M and a_beta^(2M). Therefore

\[
\boxed{-\log |\langle h_{\beta,M},h_{G,M}\rangle|^2
=\frac M{16\beta^2}(1+O(\beta^{-1})).}
\tag{7}
\]

The relative error in (7) is independent of M: it is the same scalar
logarithmic expansion multiplied by M. No assumption `M/beta^3->0` is
needed to conclude divergence when `M/beta²->infinity`.

* If M/beta²->0, squared fidelity tends to one.
* If M/beta²->tau in (0,infinity), squared fidelity tends to exp(-tau/16).
* If M/beta²->infinity, fidelity tends to zero and the seed norm difference
  squared tends to two.

For the product probability laws, direct Cauchy-Schwarz and
`min(p,q)<=sqrt(pq)` give

\[
1-a_\beta^M\le\|P_\beta^{\otimes M}-\gamma^{\otimes M}\|_{\rm TV}
\le\sqrt{1-a_\beta^{2M}}.
\tag{8}
\]

Thus the two complete laws become mutually distinguishable in total variation
when M/beta² diverges. For an L by L disk, M=L². Along beta proportional to
log L the actual seed is asymptotically orthogonal to its fixed-graph Gaussian
limit. The Gaussian-seed norm convergence step of DV2 cannot simply be used
uniformly along this refinement.

If an actual SU(2) Gaussian trial is wanted, first restrict gamma to the chart
ball and renormalize it, then undo the Haar unitary. Its one-face affinity is
`a_beta/sqrt(gamma(B_(pi sqrt(beta))))`. The missing Gaussian mass is
`O(poly(beta) exp(-pi² beta/2))`, so the change to the one-face logarithmic
affinity is exponentially small. After multiplication by arbitrary M this
remains a relative o(1) correction to the leading M/beta² logarithmic cost.
Thus all three fidelity regimes above, and the failure along beta~log L,
also hold for that normalized physical trial. This argument uses the
per-face logarithm; it does not assume the total omitted product mass is small.

This does not refute convergence of selected observables, a transported
non-Gaussian trial, renormalized local comparison, or actual temporal
propagation. It supplies no lower or upper bound on the four-dimensional
physical mass gap.

## 4. Covariance recalibration does not remove the first non-Gaussian cost

This is a robustness check within JC1, not a separately counted event.
For a regular Gaussian family with mean epsilon a+O(epsilon²) and covariance
I+epsilon S+O(epsilon²), S symmetric, its first density score relative to gamma is

\[
s_{a,S}(x)=a\cdot x+\tfrac12(x^TSx-\operatorname{tr}S).
\]

The radial fourth Hermite component
`H_4(z)=z²-10z+15` is orthogonal to every degree <=2 polynomial. Decompose

\[
f=H_4/24+(z-3)/12,\qquad E H_4^2=120.
\]

Consequently

\[
E(f-s_{a,S})^2
=\frac5{24}+|a|^2+\frac12\|S-I/6\|_F^2.
\tag{9}
\]

The corresponding affinity is one minus this quantity/(8 beta²), plus
O(beta^-3) on bounded parameter sets. The optimal first correction is mean
zero and covariance `(1+1/(6 beta))I`, and even then

\[
a_\beta^{\rm calibrated}
=1-\frac5{192\beta^2}+O(\beta^{-3}).
\tag{10}
\]

This is a precise local statement about regular Gaussian perturbations. It is
not claimed to optimize arbitrary correlated Gaussians on the entire growing
graph. The unavoidable fourth Hermite component already explains why merely
retuning one-face widths cannot change the product threshold in this family.

## Sources and exact mechanism read

* Schillings, Sprungk, Wacker, arXiv:1901.03958v4, section2.2, Lemma1
  statement/proof outline and Theorem2 complete proof: normalized square-root densities, local Taylor region plus
  tails. The actual SU(2) coefficients and product threshold above are derived
  here; no dimension-uniform theorem is imported.
* Katsevich and Rigollet, arXiv:2301.02168v2, Appendix E.1: Gaussian Hermite
  orthogonality and projection. Used only for the mechanism behind (9), whose
  moments are calculated explicitly here.
* NIST DLMF 10.40.1: fixed-order Bessel large-argument expansion, used as an
  independent coefficient check.
* Inherited SK1/SK2 and CBDV-DV2: actual planar Haar coordinates and the exact
  seed entering the existing full-transfer proof. Their fixed-graph complete
  operator theorem is unchanged.
