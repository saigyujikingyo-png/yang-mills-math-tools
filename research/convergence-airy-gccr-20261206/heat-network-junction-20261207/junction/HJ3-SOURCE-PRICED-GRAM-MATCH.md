# HJ3 — A source-priced Gram criterion for the complete positive heat star

**Status:** PROVED-DRAFT; exact rational geometry checks and explicitly separate floating diagnostics.  
**Base:** `7de8affd7c2d737a21c5365babd26f9e0e21b5d0`.  
**Gate:** `P1-POSITIVE-HEAT-NETWORK`; physical mass gap **OPEN**.

## Trigger, actual primary reading, and scope

HJ2 disproves a boundary-uniform relative lower bound based only on short positive heat prefixes: one marked leg among six coherent legs already costs \(e^{-5\pi^2/(12t)}\). `HJ3-TRIGGER.json` records the return to simultaneous boundary geometry before the next primary retrieval.

Two primary tools were read:

1. P. H. Schönemann, *A generalized solution of the orthogonal Procrustes problem*, Psychometrika 31 (1966), pp. 1–10, §§1–2. The scanned primary PDF was downloaded and OCR-read through p. 5, including the trace maximization and rank-deficient case. It minimizes a Frobenius residual over all orthogonal matrices, not only determinant-one matrices. <https://web.stanford.edu/class/cs273/refs/procrustes.pdf>.
2. R. S. Hamilton, *A matrix Harnack estimate for the heat equation*, Comm. Anal. Geom. 1 (1993), 113–126. The primary text of Theorem 1.1 and its maximum-principle proof, plus Corollary 4.4 and its stated curvature hypotheses, was read. The scalar theorem assumes a positive bounded heat solution on a compact manifold. Corollary 4.4 additionally uses nonnegative sectional curvature and parallel Ricci tensor, both valid on the unit round sphere. <https://intlpress.com/site/pub/files/_fulltext/journals/cag/1993/0001/0001/CAG-1993-0001-0001-a006.pdf#page=3>.

Retrieval refs: `turn523497676view0`, `turn523497676view1`; the Procrustes OCR files record the actual page reads. The result below is our application to one shared-link heat junction. Neither source supplies actual Wilson probability of the geometric event.

## Frozen junction and admissible change of variable

Use HJ1's exact reduction to \(S^3\): six centers \(v_i\in S^3\), positive clocks \(t_i\), signs \(\sigma_i\), and nonnegative measurable sources \(W_0,W_1\). All depend only on their explicitly retained arguments \(R\), except for the displayed possible dependence of \(W_j(u,R)\) on the integrated link. Set

\[
F_0(u)=\prod_{i=1}^6h_{t_i}(u\cdot v_i),\qquad
F_\sigma(u)=\prod_{i=1}^6h_{t_i}(u\cdot\sigma_i v_i),
\quad K_j[W]=\int W(u,R)F_j(u)du,
\tag{HJ3.1}
\]

where \(h_t(\cos\theta)=H_t(\theta)\). No source, scalar, center mark, or endpoint is discarded.

Every \(O\in O(4)\) preserves normalized Haar measure viewed as uniform measure on \(S^3\). It is a legal conditional integration change of variable. It is not claimed to be a gauge symmetry of the entire retained Wilson configuration. In particular, determinant-minus-one maps are allowed here, with their full source transformation explicitly priced.

## HJ3-A: the simultaneous signed Gram defect

For any positive weights \(w_i\), define

\[
N_w=\sum_iw_i\sigma_i v_iv_i^T,\qquad
\delta_w^2=\min_{O\in O(4)}\sum_iw_i|Ov_i-\sigma_iv_i|^2.
\]

Then

\[
\boxed{\delta_w^2=2\sum_iw_i-2\|N_w\|_*.}
\tag{HJ3.2}
\]

Here \(\|\cdot\|_*\) is the sum of the absolute eigenvalues of the real symmetric matrix \(N_w\). A minimizer is \(O=\operatorname{sign}(N_w)\), with an arbitrary orthogonal involution on its zero eigenspace. No inverse of a possibly singular covariance is needed.

Moreover, \(\delta_w=0\) if and only if

\[
v_i\cdot v_j=0\quad\text{whenever }\sigma_i\ne\sigma_j.
\tag{HJ3.3}
\]

Equivalently, the plus and minus spans are orthogonal. With
\(A=\sum_{\sigma_i=1}w_i v_iv_i^T\) and
\(B=\sum_{\sigma_i=-1}w_i v_iv_i^T\), this is \(AB=0\).

**Proof.** Expand the squared residual to get \(2\sum w_i-2\operatorname{Tr}(ON_w)\). Diagonalize \(N_w\). For every orthogonal \(O\), its diagonal entries in that basis lie in \([-1,1]\), so the trace is at most \(\sum|\lambda_j|\); the stated sign matrix attains the bound. If the residual is zero, orthogonality of \(O\) gives \(v_i\cdot v_j=\sigma_i\sigma_jv_i\cdot v_j\). Conversely, act as \(+I\) and \(-I\) on the two orthogonal spans and extend orthogonally. Positive weights make this equivalent to \(AB=0\). \(\square\)

This is a statistic of all six boundary centers and all six labels, not a separate-leg occupation criterion.

## HJ3-B: an all-time heat log-Lipschitz constant

For the normalization \(\partial_tH=\frac12\Delta H\), define

\[
L(t)=\min\left\{\frac\pi t,
\left[\frac4t\log\frac{H_{t/2}(I)}{H_t(-I)}\right]^{1/2}\right\}.
\tag{HJ3.4}
\]

Then for every two centers \(v,v'\in S^3\) and every \(u\in S^3\),

\[
|\log h_t(u\cdot v)-\log h_t(u\cdot v')|
\le L(t)\,d_{S^3}(v,v').
\tag{HJ3.5}
\]

**Proof and normalization check.** Apply Hamilton's scalar Theorem 1.1 with nonnegative Ricci curvature to \(f(s,x)=H_{t/2+2s}(x)\), \(0\le s\le t/4\). This solves \(\partial_sf=\Delta f\) and is bounded above by \(H_{t/2}(I)\). At \(s=t/4\), the theorem gives
\(|\nabla\log H_t|^2\le(4/t)\log[H_{t/2}(I)/H_t(x)]\). The spherical kernel is radially decreasing by Nowak–Sjögren–Szarek Corollary 2, so \(H_t(x)\ge H_t(-I)>0\).

For the first alternative in (HJ3.4), Hamilton Corollary 4.4 with time \(t/2\) gives \(\operatorname{Hess}\log H_t\succeq-g/t\). To avoid the singular initial delta measure, apply the corollary to \(H_{\varepsilon+2s}\) for \(s>0\), then let \(\varepsilon\downarrow0\) at fixed positive \(t=2s\). Along a radial unit geodesic, the derivative starts at zero at the pole, hence \((\log H_t)'(\theta)\ge-\theta/t\). Radial monotonicity also gives this derivative \(\le0\). Therefore \(|\nabla\log H_t|\le\pi/t\). Integrating the center gradient along a shortest geodesic proves (HJ3.5). \(\square\)

The \(\pi/t\) alternative is fully explicit; the second can improve large-time use. The normalization is auxiliary sphere heat time, not physical Wilson transfer time.

## HJ3-C: exact scalar comparison with the source charge retained

For a retained-data-measurable \(O\in O(4)\), put

\[
C_O=\sum_iL(t_i)d_{S^3}(Ov_i,\sigma_iv_i),\qquad
\Xi_O=\frac{K_0[W_1\circ O]}{K_0[W_0]},
\quad (W_1\circ O)(u,R)=W_1(Ou,R),
\tag{HJ3.6}
\]

assuming finite integrals and \(K_0[W_0]>0\). Then, even for sources with zeros,

\[
\boxed{e^{-C_O}\Xi_O
\le \frac{K_\sigma[W_1]}{K_0[W_0]}
\le e^{C_O}\Xi_O.}
\tag{HJ3.7}
\]

With \(w_i=L(t_i)\), the Procrustes choice gives the computable bound

\[
C_O\le \widehat C:=\frac\pi2
\sqrt{\left(\sum_i L(t_i)\right)\delta_L^2}.
\tag{HJ3.8}
\]

For equal clocks, the simpler alternative \(L=\pi/t\) yields
\(\widehat C=\pi^2\sqrt6\,\delta_1/(2t)\).

**Proof.** Substitute \(u\mapsto Ou\) into the numerator. The ratio of the resulting heat products is \(e^{D_O(u)}\), where

\[
D_O(u)=\sum_i\left[\log h_{t_i}(u\cdot O^T\sigma_i v_i)
-\log h_{t_i}(u\cdot v_i)\right].
\]

Equation (HJ3.5) gives \(|D_O(u)|\le C_O\). Multiply by the nonnegative transformed source and integrate. This proves (HJ3.7) without dividing by a potentially vanishing source. The chord-geodesic inequality \(d(v,v')\le(\pi/2)|v-v'|\), followed by weighted Cauchy–Schwarz and (HJ3.2), proves (HJ3.8). \(\square\)

If \(W_0>0\) almost everywhere, the exact identity behind this bound is

\[
\frac{K_\sigma[W_1]}{K_0[W_0]}
=\mathbb E_{\mu_0}\left[
\frac{W_1(OU,R)}{W_0(U,R)}e^{D_O(U)}\right],
\quad d\mu_0=\frac{W_0F_0}{K_0[W_0]}du.
\tag{HJ3.9}
\]

For exterior-measurable common sources, or an explicitly \(O\)-invariant common internal source, \(\Xi_O=1\). Otherwise it remains an actual source-relative scalar. If \(\delta_L=0\), the heat price vanishes exactly at every positive time; equality of the class scalars still requires \(\Xi_O=1\).

## Exact comparison examples and scope controls

For five plus centers equal to \(v\) and one minus center \(w\), let \(c=v\cdot w\). At equal weights,

\[
\delta_1^2=12-2\sqrt{36-20c^2}.
\tag{HJ3.10}
\]

This follows by diagonalizing \(5vv^T-ww^T\); its two nonzero eigenvalues have opposite signs for \(|c|<1\), and their absolute sum is \(\sqrt{36-20c^2}\). At \(c=0\), a common reflection maps the six centers exactly, so the source-free marked ratio is one. At \(|c|=1\), \(\delta_1=2\), and HJ2's exponential barrier is consistent with the nonvanishing \(t^{-1}\) price here.

A full-rank favorable SU(2) configuration can have the five plus centers spanning a three-dimensional space and the minus center spanning its orthogonal complement. `heat_junction_checks.py` verifies one such configuration using rational coordinates. The matching reflection has determinant \(-1\); silently restricting to SO(4) would discard it. The same checker deliberately uses \(W(u)=1+u_0/2\) to confirm that an internal source is not invariant under this reflection.

U(1), viewed as \(S^1\), admits the corresponding two-dimensional Procrustes calculation and can satisfy its own orthogonality criterion. It cannot support the three-plus-one-dimensional full-rank arrangement above. This dimensional distinction is not yet a Coulomb-phase exclusion theorem: the missing input is the actual joint boundary/source law, not the existence of an isolated favorable configuration. Massive Gaussian or rare center sectors are likewise not excluded by changing the local integration variable; every original mark remains present.

## Composition under the actual common outer law

Let \(d\rho(R)\) be the actual nonnegative exterior/clock measure, including the original scalar factors. Define \(Z_j=\int K_j[W_j;R]d\rho\) and

\[
d\nu_0(R)=\frac{K_0[W_0;R]}{Z_0}d\rho(R).
\]

Then (HJ3.7) integrates to

\[
\mathbb E_{\nu_0}[\Xi_Oe^{-C_O}]
\le Z_\sigma/Z_0\le
\mathbb E_{\nu_0}[\Xi_Oe^{C_O}].
\tag{HJ3.11}
\]

For the symmetric common law
\(d\mathbb Q=(K_0+K_\sigma)d\rho/(Z_0+Z_\sigma)\), if both conditional scalars are positive,

\[
\left|\frac{Z_0-Z_\sigma}{Z_0+Z_\sigma}\right|
\le\mathbb E_{\mathbb Q}
\tanh\!\left(\frac{C_O+|\log\Xi_O|}{2}\right).
\tag{HJ3.12}
\]

This follows from the exact conditional bias \((K_0-K_\sigma)/(K_0+K_\sigma)\), whose absolute value is \(\tanh(|\log(K_\sigma/K_0)|/2)\). The correct scalar-tilted outer law is essential. No independent-Haar occupation law, normalized endpoint overlap alone, or hidden change of source is substituted for it.

The new return is a complete-junction relative geometric criterion with a computable \(4\times4\) matrix and an explicit source price. What remains **OPEN** is favorable occupation of this criterion under the genuine coupled Wilson common law at a useful physical blocking scale, its compatible multi-link sewing, and the separate P2/P3 physical spectral and continuum gates.
