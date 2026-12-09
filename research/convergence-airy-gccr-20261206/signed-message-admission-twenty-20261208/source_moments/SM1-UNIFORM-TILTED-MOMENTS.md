# SM1 — field-uniform finite-degree moments in the actual SU(2) heatbath

Status: PROVED-DRAFT. A conditional finite-degree theorem, not a global
Wilson hypercontractive or spectral-gap claim.

## Failed bound and return

APO20 SP5 prices a normalized degree-one loop source by O(beta^2). An actual
exceptional probability O(log(beta)/beta) is insufficient after this
pointwise price. Direct Haar comparison loses exp(O(h)); Euclidean
log-concave polynomial theorems do not apply to an S3-supported measure.
The return retains the exact tilted geometry and cancellations in the source.

Let p_H(du)=exp(H dot u)du/F0(|H|), probability Haar on S3, and V_L be all
quaternion-coordinate polynomials of degree at most L restricted to S3.
For every integer p>=2 an explicit K_(L,p)<infinity, independent of H and
source coefficients, satisfies

\[
 E_H|F|^{2p}\le K_{L,p}(E_H|F|^2)^p,\qquad F\in V_L. \tag{SM1.1}
\]

The same bound holds for Hilbert-valued F without target-dimension loss.
Constants deteriorate with L and p; no infinite-spin uniformity is claimed.

## Exact anisotropic scaling

Rotate H=h e0. For h>=1 set x=h(1-u0). Its normalized density is

\[
 \frac{e^{-x}x^{1/2}(2-x/h)^{1/2}}{Z_h}\,1_{[0,2h]}dx,\quad
 Z_h=\int_0^{2h}e^{-x}x^{1/2}(2-x/h)^{1/2}dx.
\]

The independent transverse direction omega is uniform on S2, and
z_-=2/(3e)<=Z_h<=z_+=sqrt(pi/2).
The inherited Fischer decomposition, expanded at u0=1, reads exactly

\[
 F=\sum_{\ell=0}^L\sum_a\sum_{j=0}^{L-\ell}
 b_{\ell aj}x^{j+\ell/2}(2-x/h)^{\ell/2}Y_{\ell a}(\omega). \tag{SM1.2}
\]

The Y's are probability-orthonormal S2 harmonics. The rescaled coefficient
b_(ell,aj) equals h^(-j-ell/2) times the original radial Taylor coefficient.
These coefficients retain the different radial and transverse orders.

Set C_(n,alpha)[i,j]=1/(i+j+alpha+1), q_(n,alpha)=1/tr(C^-1), and

\[
 m_L=\frac{e^{-1}}{z_+}\min_{0\le\ell\le L}q_{L-\ell,\ell+1/2}>0.
\]

Angular orthogonality and restriction to x in [0,1] give

\[
 E_H|F|^2\ge m_L\sum_{\ell,a,j}|b_{\ell aj}|^2. \tag{SM1.3}
\]

Indeed 2-x/h>=1 and exp(-x)>=exp(-1), and each radial polynomial has the
displayed positive Cauchy Gram matrix. Source interference is retained.

The addition formula gives sum_a |Y_(ell,a)(omega)|^2=2ell+1. Define

\[
 W_L(x)=\sum_{\ell=0}^L(2\ell+1)2^\ell
                  \sum_{j=0}^{L-\ell}x^{2j+\ell}.
\]

Coefficient Cauchy–Schwarz yields |F|^2<=||b||^2 W_L(x), hence

\[
 E_H|F|^{2p}\le\frac{\sqrt2}{z_-}\|b\|^{2p}
       \int_0^\infty e^{-x}x^{1/2}W_L(x)^p dx. \tag{SM1.4}
\]

A usable explicit constant for L>=1 is

\[
 K_{L,p}=\max\left\{(e^2d_L)^{p-1},
 \frac{\sqrt2}{z_-m_L^p}
       \int_0^\infty e^{-x}x^{1/2}W_L(x)^p dx\right\},
 \quad d_L=\frac{(L+1)(L+2)(2L+3)}6. \tag{SM1.5}
\]

Take K_(0,p)=1. The integral is a finite sum of Gamma values. For h<=1,
p_H>=exp(-2) Haar and the Haar reproducing diagonal is d_L, so
sup|F|^2<=(e^2d_L)E_H|F|^2, proving the first term. Rotation invariance of
V_L covers every H, including zero. Combining (SM1.3–4) proves the theorem.

For Hilbert-valued F=(F_a), Minkowski in Lp gives
||sum |F_a|^2||_p <= sum || |F_a|^2 ||_p
<= K^(1/p)sum E|F_a|^2. Finite polynomial rank suffices also for a separable
Hilbert target. This proves the vector claim. QED.

## Consequence, zero additional cycles

For any measurable one-link event E,

\[
 \frac{E_H[|F|^2 1_E]}{E_H|F|^2}
 \le K_{L,p}^{1/p}p_H(E)^{1-1/p}. \tag{SM1.6}
\]

Coefficients and H may depend on a frozen exterior. This does not replace
the source-biased outer marginal by the unweighted outer marginal.

## Source distillation

Dai–Xu, Spherical Harmonics, arXiv:1304.2585v1,
https://arxiv.org/pdf/1304.2585 : Section1 Theorem1.3 supplies the inherited
decomposition. Section2 (2.8), Corollary2.7 and its proof were freshly read
for the all-coefficient evaluation bound. The tilted moment proof is ours.

SciSpace discovered Dai–Feng–Tikhonov arXiv:1408.1877 and Carbery–Wright
MRL8 (2001), DOI10.4310/mrl.2001.v8.n3.a1. Indexed theorem hypotheses were
checked but attempted PDF opens failed. These are scope/discovery leads,
not completed proof reads and not dependencies. No log-concavity of the
full spherical or Wilson measure is asserted.
