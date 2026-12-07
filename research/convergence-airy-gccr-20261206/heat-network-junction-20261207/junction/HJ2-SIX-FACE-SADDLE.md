# HJ2 — The scalar cost of conflicting centers at a shared heat link

**Status:** PROVED-DRAFT (small-time theorem); EXACT-FINITE-CERTIFICATE (separate whole-spin enclosures).  
**Base:** `7de8affd7c2d737a21c5365babd26f9e0e21b5d0`.  
**Gate:** `P1-POSITIVE-HEAT-NETWORK`; physical mass gap **OPEN**.

## Event and source scope

HJ1 supplies the complete invariant projector, but positivity of that projector cannot bound the relative center-mark scalar. `HJ2-TRIGGER.json` records this obstruction before retrieval. The primary return is Nowak–Sjögren–Szarek, *Sharp estimates of the spherical heat kernel*, arXiv:1802.09385v2, 2 September 2018 (published 2019). The reading covered Theorem 1 and Corollary 2, the circle periodization and dimension recurrence (1)–(2), and §§4.2–4.4 on the image remainder near and away from the antipode. The source uses unnormalized sphere area and generator \(\Delta\); both are changed explicitly below. Its scope is a round-sphere heat kernel, not a Wilson-sector probability estimate.

Primary source: <https://arxiv.org/pdf/1802.09385>. Retrieval refs: `turn221340191view0`, `turn488336970view0`.

## Exact model: all six factors still share one link

Let \(n\ge2\), choose a nonempty proper set \(M\subset\{1,\ldots,n\}\) of marked legs, and set \(k=|M|\). Fix \(\lambda_i>0\) and use clocks \(t_i=\lambda_i t\). Define

\[
K_M(t)=\int_{SU(2)}\prod_{i\notin M}H_{\lambda_it}(u)
                      \prod_{i\in M}H_{\lambda_it}(-u)du,
\quad
K_\varnothing(t)=\int\prod_iH_{\lambda_it}(u)du.
\tag{HJ2.1}
\]

This is the conditional six-face junction at aligned retained staples when \(n=6\). The other links can all be identity, so the background is admissible. No claim is made that this background has substantial probability under the actual Wilson outer law. The marked subset is a local mark record; it is not silently identified with a complete global twist sector.

Put

\[
a=\sum_{i\notin M}\lambda_i^{-1},\quad
b=\sum_{i\in M}\lambda_i^{-1},\quad s=a+b,\quad
\theta_*=\frac{b\pi}{s},\quad c_* =\frac{\pi^2ab}{2s}.
\tag{HJ2.2}
\]

## HJ2-A: complete leading asymptotic, including the scalar prefactor

As \(t\downarrow0\), with the finite clock-shape vector \(\lambda\) fixed,

\[
\boxed{
\frac{K_M(t)}{K_\varnothing(t)}
=\frac{2s}{t}
\frac{\theta_*^{n-k}(\pi-\theta_*)^k}{\sin^{n-2}\theta_*}
e^{-c_*/t}\,[1+O_{\lambda,n}(t)].}
\tag{HJ2.3}
\]

The power \(t^{-1}\) is genuine. The mixed-sign minimizing set is a two-sphere of quaternion directions, whereas the unmarked minimum is an isolated point.

**Proof.** Write \(u=(\cos\theta,\sin\theta\,\omega)\), \(0\le\theta\le\pi\), \(\omega\in S^2\). Normalized Haar measure has radial density \((2/\pi)\sin^2\theta\,d\theta\). Starting from the circle image formula, or directly Poisson-summing the character series (HJ1.1), gives

\[
H_t(\theta)=A t^{-3/2}e^{t/2}\frac1{\sin\theta}
\sum_{\ell\in\mathbb Z}(\theta-2\pi\ell)
e^{-(\theta-2\pi\ell)^2/(2t)},\qquad A=\sqrt{\pi/2}.
\tag{HJ2.4}
\]

At \(\theta=0,\pi\), interpret this as its smooth limiting value. Away from the antipode the leading image is
\(A t^{-3/2}e^{t/2}(\theta/\sin\theta)e^{-\theta^2/(2t)}\).

For the mixed integral the exponent is exactly

\[
\frac{a\theta^2+b(\pi-\theta)^2}{2t}
=\frac{c_*}{t}+\frac{s(\theta-\theta_*)^2}{2t}.
\tag{HJ2.5}
\]

Since \(0<\theta_*<\pi\), all factors have an off-cut leading image on a fixed neighborhood of \(\theta_*\). There, the errors from the other images are exponentially small relative to the leading image. The remaining smooth radial amplitude is

\[
F(\theta)=\frac{\theta^{n-k}(\pi-\theta)^k}{\sin^{n-2}\theta}.
\]

The source's global heat estimate, after replacing its time by \(t/2\) and multiplying by \(|S^3|=2\pi^2\), bounds the complement of that neighborhood by a polynomial in \(t^{-1}\) times \(e^{-(c_*+c)/t}\), for some fixed \(c>0\). Thus ordinary one-dimensional Laplace expansion yields

\[
K_M(t)=A^n\!\left(\prod_i\lambda_i^{-3/2}\right)
t^{-3n/2}e^{t\sum_i\lambda_i/2}
\frac2\pi F(\theta_*)\sqrt{\frac{2\pi t}{s}}
e^{-c_*/t}[1+O(t)].
\tag{HJ2.6}
\]

For the unmarked integral the minimum is \(\theta=0\). The local image formula is uniform there after the removable singularity is filled in. Since \(\sin^2\theta\sim\theta^2\),

\[
K_\varnothing(t)=A^{n-1}\!\left(\prod_i\lambda_i^{-3/2}\right)
s^{-3/2}t^{-3(n-1)/2}e^{t\sum_i\lambda_i/2}[1+O(t)].
\tag{HJ2.7}
\]

The complement is again exponentially smaller. Dividing (HJ2.6) by (HJ2.7) and using \(A(2/\pi)\sqrt{2\pi}=2\) proves (HJ2.3). \(\square\)

## The six-face numbers

For \(n=6\) and equal clocks \(\lambda_i=1\),

| Number of marked legs \(k\) | \(\theta_*\) | Exponential cost \(c_*\) | Coefficient \(C_k\) in \(C_k t^{-1}e^{-c_*/t}\) |
|---|---:|---:|---:|
| 1 or 5 | \(\pi/6\) or \(5\pi/6\) | \(5\pi^2/12\) | \(5\pi^6/243\) |
| 2 or 4 | \(\pi/3\) or \(2\pi/3\) | \(2\pi^2/3\) | \(256\pi^6/2187\) |
| 3 | \(\pi/2\) | \(3\pi^2/4\) | \(3\pi^6/16\) |

As a normalization check, \(n=2,k=1\) gives \(\pi^2t^{-1}e^{-\pi^2/(4t)}\), agreeing with the exact two-leg identity \(K_{2,1}/K_{2,0}=H_{2t}(-I)/H_{2t}(I)\). A fictitious six-times series rule would instead assign \(H_{6t}(-I)/H_{6t}(I)\) and exponential cost \(\pi^2/12\). It undercharges the actual \(k=1\) exponent by a factor five.

For clocks \(t=c/\beta\), (HJ2.3) is \(O(\beta e^{-c_*\beta/c})\). Therefore a positive lower prefix of order \(\beta^{-1}\), together with positivity alone, does not imply a boundary-uniform marked/unmarked scalar bounded away from zero. This is a precise local conditional obstruction, not a claim that the Wilson law typically realizes this aligned background or that the global physical bias has a positive lower bound.

## Source sensitivity is explicit

If the same continuous positive \(W(u)\), independent of \(t\), is included in both integrals, the ratio in (HJ2.3) acquires the factor

\[
\frac{\displaystyle\int_{S^2}W(\cos\theta_*,\sin\theta_*\omega)d\omega_{\rm prob}}
 {W(I)}.
\tag{HJ2.8}
\]

This follows from the same Laplace argument. For merely continuous positive \(W\), this is a leading equivalence with relative remainder \(1+o(1)\). The relative \(1+O(t)\) remainder is preserved if \(W\) is \(C^2\) in neighborhoods of the relevant minimizing sets. Internal sources with zeros, \(t\)-dependent exponential tilts, or boundary restrictions require their own leading-order analysis and may change the saddle itself. Exterior sources cancel at fixed retained data. HJ2 does not transfer source-free estimates to arbitrary internal sources.

## Whole-spin finite-time verification

`heat_junction_checks.py` uses \(t=-2\log q\) with rational \(q\in(0,1)\). Then every truncated character coefficient is rational. With \(U_m\) the Chebyshev polynomial of the second kind,

\[
H_{t,N}(x)=\sum_{d=1}^{N}d\,q^{d^2-1}U_{d-1}(x).
\]

Let \(M_N=\sum_{d\le N}d^2q^{d^2-1}\). If \(r_N=4q^{2N+3}<1\),

\[
\|H_t-H_{t,N}\|_\infty\le
\varepsilon_N:=\frac{(N+1)^2q^{(N+1)^2-1}}{1-r_N},
\qquad
|K_{6,k}-K_{6,k}^{(N)}|\le6\varepsilon_N(M_N+\varepsilon_N)^5.
\tag{HJ2.9}
\]

The latter uses a telescoping product, \(|H_{t,N}|\le M_N\), and \(H_t\le M_N+\varepsilon_N\). Truncated integrals are exact integers/rationals because \(\int x^{2m}du=\operatorname{Catalan}(m)/4^m\). No positivity of the truncated kernel is assumed. Exact lower and upper intervals for the denominator and numerator produce full infinite-spin ratio enclosures. Floating values used to compare leading asymptotics are separately labeled diagnostics.

The obstruction exposed here asks for a boundary-sensitive repair: when can a common Haar-preserving change of the single shared variable align the six signed centers, and what exact source price remains? That is the next trigger, HJ3.
