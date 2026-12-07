# TR2 — finite anisotropic remainder and the degeneracy wall

Status: PROVED-DRAFT, with exact rational finite checks supplied separately. This is a finite SU(2)/SO(3) conditional integral theorem, not a distribution theorem for Wilson backgrounds. It continues TR1 at the same frozen baseline.

## Trigger and retrieved proof

TR1 removes the artificial linear-in-beta relative cost but leaves a fixed `log(3 pi)` uncertainty. A bare Gaussian determinant also fails when a smallest quaternion eigenvalue becomes multiple. We retrieved Sei–Kume, *Calculating the normalising constant of the Bingham distribution on the sphere using the holonomic gradient method*, arXiv:1304.7973v1, §3.2 Theorem 3 and §4.1 (21)–(22). Their derivation groups repeated eigenvalues before forming differential equations; the generic equations have singular denominators at multiplicities. Their series has an explicit truncation bound but becomes costly at large concentration. We adopt the operation “separate the multiplicity stratum before approximation”, not a claim that an ordinary floating ODE is a rigorous certificate. The finite remainder below is proved directly.

Primary URL: <https://arxiv.org/pdf/1304.7973>. Retrieval references: `turn332910768view0`, `turn255383021view0`, `turn255383021view3`. The new bounds below are our derivation, not statements attributed to that paper.

## 1. Nondegenerate quaternion minimum

Use TR1 notation. Suppose all three gaps `alpha_i = beta(lambda_i-lambda_0)` are positive. Write

\[
A=\operatorname{diag}(\alpha_1,\alpha_2,\alpha_3),\quad
a=\min_i\alpha_i,\quad t_1=\operatorname{tr}A^{-1},\quad t_2=\operatorname{tr}A^{-2}.
\]

Define

\[
L(A)=1+\frac{t_1}{4}
 -\left(\frac43\right)^{3/2}(1+a^{-1})e^{-a/8},
\]
\[
U(A)=1+\frac{t_1}{4}
 +\frac34(t_1^2+2t_2)+\frac{8\sqrt{2\pi}}e e^{-a/4}.
\]

**TR2.1.** Whenever `L(A)>0`,

\[
\boxed{
\frac{e^{-\beta\lambda_0}}{\sqrt\pi\sqrt{\det A}}L(A)
\le G_\beta(M)\le
\frac{e^{-\beta\lambda_0}}{\sqrt\pi\sqrt{\det A}}U(A).
}
\]

This is uniform in the ratios of the positive gaps; it requires only their minimum `a` to be large if a narrow interval is wanted. In particular, for fixed positive gaps before multiplication by beta, the relative remainder is `1 + tr(A^-1)/4 + O(a^-2)`, with the displayed finite constants.

### Proof

The two-hemisphere chart on probability Haar `S^3` gives the exact identity

\[
\Psi(A)=\frac1{\pi^2}\int_{|x|<1}
 e^{-x^TAx}(1-|x|^2)^{-1/2}\,dx.
\]

Let `Y` have density `sqrt(det A) pi^(-3/2) exp(-y^T A y)` on `R^3`, and put `s=|Y|^2`. Then

\[
\Psi(A)=\frac1{\sqrt\pi\sqrt{\det A}}F(A),\qquad
F(A)=\mathbb E[(1-s)^{-1/2}\mathbf1_{s<1}].
\]

For `0<=s<=1/2`, Taylor's formula gives

\[
1+\tfrac12s\le (1-s)^{-1/2}
 \le1+\tfrac12s+3s^2.
\]

Indeed the second derivative is `(3/4)(1-s)^(-5/2)<6`. Also

\[
\mathbb Es=\tfrac12t_1,\qquad
\mathbb Es^2=\tfrac14(t_1^2+2t_2).
\]

For the lower bound, discard `s>1/2`. The omitted contribution of `1+s/2` is bounded, using `lambda=a/4`, by

\[
\mathbb E[(1+s/2)\mathbf1_{s>1/2}]
\le e^{-a/8}\mathbb E[(1+s/2)e^{as/4}]
\le e^{-a/8}(4/3)^{3/2}(1+a^{-1}).
\]

Here the Gaussian exponential moment is `prod_i(1-a/(4 alpha_i))^-1/2 <= (4/3)^3/2`; its tilted mean of `s` is `(1/2)sum_i(alpha_i-a/4)^-1 <= 2/a`.

For the upper bound, the core is bounded by the full Gaussian moments above. On `1/2<|x|^2<1`,

\[
e^{-x^TAx}\le e^{-a/4}e^{-x^TAx/2}.
\]

TR1's upper bound applied to `A/2` bounds the annulus contribution to `F` by

\[
e^{-a/4}\sqrt\pi\sqrt{\det A}\,\Psi(A/2)
\le \frac{4\sqrt\pi}e e^{-a/4}
\prod_i\sqrt{\frac{\alpha_i}{1+\alpha_i/2}}
\le \frac{8\sqrt{2\pi}}e e^{-a/4}.
\]

Combine these estimates and multiply by `exp(-beta lambda_0)`. No asymptotic exchange is used. □

### Rational certificate form

The following deliberately weaker expressions use only rational arithmetic and bounded exponentials:

\[
L_{\mathbb Q}(A)=1+t_1/4-\frac85(1+a^{-1})e^{-a/8},
\]
\[
U_{\mathbb Q}(A)=1+t_1/4+\frac34(t_1^2+2t_2)+8e^{-a/4}.
\]

They are valid because `(4/3)^(3/2)<8/5` and `8 sqrt(2pi)/e<8`. The latter follows already from `pi<22/7`, `e>8/3`. Positive Taylor series with a geometric tail enclose each exponential exactly; no floating comparison is used for the acceptance check.

For two tensors with the same `lambda_0`,

\[
\frac{G_1}{G_0}\in
\sqrt{\frac{\det A_0}{\det A_1}}
\left[\frac{L(A_1)}{U(A_0)},\frac{U(A_1)}{L(A_0)}\right].
\]

Use the actual allowed tensors from TR1, `M0=diag(-1,-1/2,0)` and `M1=diag(-1,-1,1/2)`. At beta 64 their common minimum is `-3/2`; their positive gap vectors are `64(1,2,3)` and `64(1,1,4)`. The ratio is therefore certified in a narrow interval around `sqrt(3/2)`, rather than charged `exp(O(beta))`. See CHECKS.json for the exact interval.

## 2. A multiple minimum changes the entropy power

**TR2.2.** If the quaternion gaps are `(0,a,b)` with `a,b>0` (one additional zero beyond `lambda_0`),

\[
\Psi(0,a,b)=\frac1\pi\int_{x^2+y^2<1}e^{-ax^2-by^2}\,dx\,dy.
\]

Consequently, with `a_*=min(a,b)`,

\[
\frac{1-2e^{-a_*/2}}{\sqrt{ab}}
\le \Psi(0,a,b)\le\frac1{\sqrt{ab}},
\]

where a negative lower bound may be replaced by zero. Proof: the last two coordinates of Haar `S^3` are uniform in the unit disk, then a two-dimensional Gaussian tail with parameter `a_*/2` is at most `2e^-a_*/2`. □

Take two further allowed three-quaternion tensors

\[
M_{\rm reg}=\operatorname{diag}(-1/2,-1/2,0),\qquad
M_{\rm wall}=\operatorname{diag}(-1,-1/2,1/2).
\]

Their quaternion eigenvalues are respectively `(-1,0,0,1)` and `(-1,-1,0,2)`, so the classical minima agree exactly. The first has gaps `beta(1,1,2)`; the second has gaps `(0,beta,3beta)`. TR2.1–2 prove

\[
\boxed{\frac{G_\beta(M_{\rm wall})}{G_\beta(M_{\rm reg})}
\sim \sqrt{\frac{2\pi}{3}}\,\sqrt\beta.}
\]

The wall tensor has full matrix rank three: this is a degeneracy of the minimizing quaternion direction, not matrix rank deficiency. All coefficients lie in `[-1,1]` and are realized by the three Wilson quaternion terms in TR1. This is an exact admissible-background countercontrol to “equal classical minimum implies a uniformly bounded relative scalar”. It is not a claim that either tensor has positive point mass in the actual Wilson law.

## 3. Return and next obstruction

TR1's fixed interval is replaced by a finite shrinking interval on a regular stratum; the wall is priced separately with its correct `sqrt(beta)` weight. But even a rare wall neighborhood can now dominate an outer reference expectation after `G` tilting. A high-probability regular event under an unweighted reference law is insufficient. TR3 must retain the spectral proxy and quantify the wall contribution under the actual tilted law, while preserving the separate reference class scalar and endpoints.

## Guards

- No claim of non-Abelian exclusivity: Gaussian fluctuation determinants and multiplicity changes occur in many compact integrals. The admissible quaternion realization is SU(2); the estimates alone cannot distinguish the four-dimensional U(1) phase.
- A massive Gaussian reference satisfies the analogous positive-gap calculation; its determinant is not erased.
- All outer/source/center modes remain in the exact expectation. No low-spin or fixed-source truncation has been introduced.
- No conclusion on infinite-volume or continuum mass gap, endpoint block acceptance, or common-law tensor occupation follows without further estimates.
