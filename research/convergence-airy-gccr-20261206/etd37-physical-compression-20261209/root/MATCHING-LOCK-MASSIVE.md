# R3 — Typical global matching locks in a massive theory

2026-12-09. **PROVED-DRAFT** exact massive Gaussian control. This is not
four-dimensional Wilson and is not substituted for its measure. It tests a
proposed implication for the newly admitted R1 channel.

## 1. Actual obstruction and source mechanism

R2 showed that negative exchange cycles are not a non-Abelian diagnostic.
Replacing that test by typical exchange uncertainty is still unsafe: complete
replica matching can accumulate information over many physical modes even when
the full physical transfer has a fixed spectral gap. This differs from the
inherited TS4 heat-diagonal essential-supremum counterexample.

Retrieved primary proof: van Erven–Harremoës,
[Rényi Divergence and Kullback–Leibler Divergence, arXiv:1206.2459](https://arxiv.org/pdf/1206.2459),
Theorem 28 and proof, finite-product additivity, specialized to order 1/2.
This is multiplicativity of Hellinger affinity. NIST
[DLMF 18.18.28](https://dlmf.nist.gov/18.18.E28) provides the exact Mehler
expansion; Hermite orthogonality gives the spectrum below. We separately
evaluate the Gaussian integral and both source normalizations explicitly.

## 2. Complete massive physical transfer

Let γ_d be standard Gaussian measure on R^d. For fixed 0<ρ<1 let

\[
 (P_\rho f)(x)=\mathbb E f(\rho x+\sqrt{1-\rho^2}Z),\quad Z\sim\gamma_d.
\]

This is the vacuum Doob transform of d independent harmonic oscillators at
a fixed positive physical time. With conventional oscillator H=-Δ+|x|²,
ρ=e^{-2t}; a coordinate rescaling gives the stated standard γ_d.
Complete tensor Hermites have eigenvalues ρ^{|α|}. Consequently

\[
 \|P_\rho-\Pi\|=\rho\quad\text{for every }d.
 \tag{R3.1}
\]

Apply the EXACT exchange law Γ_d from R1; its signed operator therefore has
\|S_d\|=ρ, including all sources and every Hermite degree.

## 3. Matching posterior and its true typical law

Relative to γ_d, the kernel is

\[
 p_\rho(x,y)=(1-\rho^2)^{-d/2}
 \exp\!\frac{2\rho x\cdot y-\rho^2(|x|^2+|y|^2)}{2(1-\rho^2)}.
\]

The two matching densities a,b are individually normalized on the ordered
space with base measure gamma_d^{tensor 4}. After choosing unordered
representatives, their separate integrals need not be one; their half-sum is
the normalized quotient law. All integrals below are first evaluated on the
ordered space, and only invariant quantities are then passed to the quotient.
Set
u=(x₁−x₂)/√2, v=(y₁−y₂)/√2. Endpoint square terms cancel, so

\[
 \log(a/b)=\frac{2\rho}{1-\rho^2}u\cdot v,\qquad
 \xi=\tanh\!\frac{\rho\,u\cdot v}{1-\rho^2}.
 \tag{R3.2}
\]

The sum coordinates have identical laws for both matchings. In the difference
coordinates the laws are centered Gaussians with covariance blocks

\[
 \Sigma_\pm=\begin{pmatrix}I&\pm\rho I\\\pm\rho I&I\end{pmatrix}.
\]

Multiplying their square-root densities gives
(2π)^{-d}(1−ρ²)^{-d/2}exp[-(|u|²+|v|²)/(2(1−ρ²))]. Its full integral is

\[
 H(a,b)=\int\sqrt{ab}\,d\gamma_d^{\otimes4}
 =(1-\rho^2)^{d/2}=:h_d.
 \tag{R3.3}
\]

Changing to unordered representatives leaves every absolute-value or square
quantity invariant and gives exactly the same Γ_d expectation. Under the
true mixture (a+b)/2,

\[
 1-\mathbb E_{\Gamma_d}|\xi|
 =\int\min(a,b)\le h_d,
\]

\[
 \mathbb E_{\Gamma_d}(1-\xi^2)
 =\int\frac{2ab}{a+b}\le h_d.
 \tag{R3.4}
\]

Both inequalities use the SAME actual common law, not independent surrogate
observations. In particular, for any 0<ε<1,

\[
 \Pr_{\Gamma_d}(|\xi|\le1-\varepsilon)\le h_d/\varepsilon.
 \tag{R3.5}
\]

At ρ=1/2 and d=100, h_d=(3/4)^50≈5.6632×10^-7, while the complete
signed norm is exactly 1/2. No rare low mode or omitted source explains the
separation; it follows from ordinary independent massive physical modes.

## 4. Consequence and next obstruction

Global matching uncertainty becomes exponentially small in the number of
degrees of freedom although the signed operator keeps a fixed contraction.
Thus a criterion demanding a positive typical fraction of uncertain GLOBAL
matches is too strong as a necessary mechanism for a physical gap. A successful
use of R1 must retain cancellation/full-source structure or find a valid local
physical construction. This does not show that any particular sufficient
uncertainty bound is false; it shows that it can lose all strength in a known
massive control.

There are no raw gauge coordinates here. The phenomenon survives perfect
physical coordinate alignment and must be distinguished from ETD27's local
raw-link gauge lock. It also differs from TS4's rare-coordinate supremum:
(R3.4)–(R3.5) are true typical-law statements.

The natural attempted repair is a spatially local physical replica exchange.
For gauge theory the physical Hilbert space does not factor across a spatial
cut. We therefore next compute the Gauss projection of a local swap, including
its boundary-charge dimension factors, before assuming a local Z₂ orbit law.
