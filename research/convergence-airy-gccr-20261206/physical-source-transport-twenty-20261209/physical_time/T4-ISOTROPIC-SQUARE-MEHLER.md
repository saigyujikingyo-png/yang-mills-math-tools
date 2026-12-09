# T4 — the actual isotropic one-square physical spectral limit

**Final novelty status: WITHDRAWN-CONCURRENT-DUPLICATE (zero event credit).**
The same complete operator limit is proved in incoming ETD38 SC5 sections 2--3.
This valid proof draft is preserved as a same-team reconstruction; see
`LATE-INTAKE-ETD38.md`.

**PROVED-DRAFT.** A finite connected continuous SU(2) Wilson model with
four original spatial links and one magnetic plaquette. This is not a
periodic three-dimensional spatial lattice. Every temporal and magnetic
factor of this stated graph is retained.

## Theorem T4.1

Let `A_beta=M_beta K_beta^4 M_beta` on the class functions of SU(2),
where `M_beta(g)=exp(beta Re(g)/2)` and the normalized electric
convolution has multiplier `c_n(beta)=I_(n+1)/I_1`. Order its full
physical spectrum `lambda_0>lambda_1>=...>=0`. Then

\[
 \boxed{\lim_{\beta\to\infty}\frac{\lambda_1}{\lambda_0}
       =17-12\sqrt2\approx0.0294372515.} \tag{T4.1}
\]

More generally, for each fixed k>=0,

\[
 e^{-\beta}\lambda_k(A_\beta)
 \longrightarrow (\sqrt2-1)^3(3-2\sqrt2)^{2k}. \tag{T4.2}
\]

The proof controls all omitted representations through operator-norm
convergence, rather than taking a fixed spin cutoff and extrapolating it.

## 1. Exact physical graph reduction

Gauge-transforming a spanning tree reduces the four-edge cycle to its
holonomy g, with Haar prior and conjugation invariance. The original
electric product multiplies character `chi_n(g)` by `c_n(beta)^4`:
all four edge representations on a Gauss-invariant cycle agree. Thus the
displayed A is exactly the original physical transfer. This reduction is
inherited from FULL-CLOCK-MAGNETIC E4 and ETD35 R6; it is not counted as
a new result. The new step is its complete large-beta spectrum.

Put `p_beta(g)=exp(beta Re(g))/F0(beta)` and `p_beta^{*q}` for its
q-fold Haar convolution. After removing the common scalar exp(beta),
the operator has kernel

\[
 e^{-\beta(1-\operatorname{Re}g)/2}\,
 p_\beta^{*4}(gh^{-1})\,
 e^{-\beta(1-\operatorname{Re}h)/2}. \tag{T4.3}
\]

## 2. A finite-convolution local limit with a global bound

Use unit quaternions `g=exp(i x.sigma/sqrt(beta))`, with
`|x|<pi sqrt(beta)`. Probability Haar has density

\[
 j_\beta(x)=\frac{\beta^{-3/2}}{2\pi^2}
 \left(\frac{\sin(|x|/\sqrt\beta)}{|x|/\sqrt\beta}\right)^2.
\]

For each fixed positive integer q, uniformly on compact z sets,

\[
 \frac{\beta^{-3/2}}{2\pi^2}
 p_\beta^{*q}(\exp(i z.\sigma/\sqrt\beta))
 \longrightarrow \varphi_q(z)
 =(2\pi q)^{-3/2}e^{-|z|^2/(2q)}. \tag{T4.4}
\]

There are constants C_q,c_q>0 independent of beta>=1 such that

\[
 p_\beta^{*q}(g)\le C_q\beta^{3/2}
       e^{-c_q\beta d(g,I)^2}. \tag{T4.5}
\]

Here is a direct proof, included to avoid importing an unverified
uniform compact-group central-limit theorem. Haar integration in the
identity cap `d(g,I)<=beta^(-1/2)` gives
`F0(beta)>=c exp(beta) beta^(-3/2)` for an absolute c>0.
The inequality `1-cos r>=2r^2/pi^2` on [0,pi] proves T4.5 for q=1.
For a product of q increments, bi-invariance and Cauchy-Schwarz give
`sum r_i^2>=d(g,I)^2/q`. Extract half of the Gaussian exponent to
pay this displacement, and integrate the remaining Gaussian bounds in
the first q-1 variables. Each such integral is O(beta^(-3/2)), yielding
the stated beta^(3/2) prefactor.

For q=1, rescale the exact Haar integral defining F0. Taylor expansion
on bounded x sets and the preceding Gaussian domination give
`exp(-beta) beta^(3/2)F0(beta)->sqrt(2/pi)`. They also give T4.4.
For q>1, write the exact q-1 convolution integral in exponential
coordinates. On bounded variables the group product has leading
argument `z-sum x_i`, since the rescaled Baker-Campbell-Hausdorff
remainder tends to zero. The first q-1 Gaussian bounds dominate all
integration variables; the final scaled density is bounded. Dominated
convergence gives the ordinary Gaussian convolution T4.4. This proof
uses fixed q, never q growing with beta.

## 3. Unitary rescaling and Hilbert--Schmidt convergence

Embed L2(SU(2),Haar) isometrically into L2(R3) by

\[
 (U_\beta f)(x)=j_\beta(x)^{1/2}
 f(\exp(i x.\sigma/\sqrt\beta)),
\]

with zero extension outside the radius-pi sqrt(beta) ball. The cut locus
has Haar measure zero. The rescaled kernel of `exp(-beta)A_beta`,
also extended by zero, converges pointwise to

\[
 G_4(x,y)=(8\pi)^{-3/2}
 \exp\left[-\frac{|x-y|^2}{8}
           -\frac{|x|^2+|y|^2}{4}\right]. \tag{T4.6}
\]

The square-root Haar densities cancel the beta^(3/2) kinetic prefactor.
Moreover T4.5 and the magnetic deficit bound give, for every beta>=1,

\[
 |\widetilde A_\beta(x,y)|
 \le C\exp[-(|x|^2+|y|^2)/\pi^2].
\]

This is square integrable on R6. Hence the kernels converge in
Hilbert--Schmidt norm, and therefore in operator norm. The rescaling
intertwines conjugation with ordinary SO(3) rotations, so the same
convergence holds on the common radial subspace. No growing spin modes
are omitted in this argument.

## 4. The exact physical Mehler spectrum

More generally the one-coordinate Gaussian operator with increment
variance sigma>0 has kernel

\[
 G_\sigma(x,y)=(2\pi\sigma)^{-1/2}
 e^{-(x-y)^2/(2\sigma)-(x^2+y^2)/4}.
\]

Completing the square, or the Hermite generating formula DLMF18.18.28,
gives eigenvalues

\[
 \rho_\sigma^{m+1/2},\qquad
 \rho_\sigma=\frac{\sigma+2-\sqrt{\sigma(\sigma+4)}}2,
 \quad m=0,1,\ldots. \tag{T4.7}
\]

For completeness the positive ground state is proportional to
`exp[-sqrt(sigma(sigma+4)) x^2/(4 sigma)]`; its integral eigenvalue is
`sqrt(rho_sigma)`. Multiplying its Hermite generating function by the
kernel maps the generating parameter to `rho_sigma` times itself,
which proves all remaining eigenvalues and completeness.

For sigma=4, the three-dimensional product has eigenvalues
`rho_4^(3/2+m)`. SO(3)-invariant Hermite states occur exactly at total
degrees m=2k, with one radial state per k. Thus the physical sequence is
`rho_4^(3/2+2k)`, where `rho_4=3-2sqrt2`. Compact self-adjoint norm
convergence and the positive limiting ground eigenvalue prove T4.1--2.

## Physical interpretation and control

The one-step ratio approaches a constant below one even though the bare
coupling diverges. Assigning a physical time step a tending to zero to
this fixed graph would make `-log(lambda_1/lambda_0)/a` diverge. It
therefore calibrates a microscopic magnetic block, not a finite physical
mass in a growing spatial box. It does not contradict T3: T3 scales the
spatial coupling as h, whereas this theorem takes it equal to beta.

For a U(1) square the same proof is one-dimensional and conjugation acts
trivially. Its first ratio tends to `rho_4`, also strictly below one.
The extra square for SU(2) comes from the exact Gauss singlet selection,
not a proof that this local contraction distinguishes confinement.
