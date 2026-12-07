# GA2 — Conditional local elliptic Gaussian bound; specified paths must be paid

Status: **PROVED-DRAFT, conditional operator lemma**, plus finite free-field diagnostics. No Wilson or continuum Yang–Mills measure estimate is asserted.

## Retrieval and change in attack

The GA2 trigger was saved before searching. SciSpace located Pinele–Strapasson–Costa (2020) and related Gaussian Fisher papers. The primary paper's Eq. (7), and Lawson–Burrage–Mengersen–dos Santos (2023), Eq. (23), supply the Gaussian Fisher metric. The source formula is checked below by direct Gaussian moments. Schröfl–Floerchinger, Theorem 10 and its proof, demonstrates why a strict interior buffer can change boundary-field singularity into equivalence: a relative covariance operator, common Cameron–Martin ranges, and a trace-class cross-region projection actually enter the argument. This does not give the quantitative alpha bound for a massless twisted gauge field. The return therefore replaces “smooth kernel implies uniform Fisher” by an explicit elliptic certificate.

## Gaussian path and normalization

Use spherical square-root-density length

\[
\mathscr L(P_t)=\frac12\int_0^1\sqrt{I(t)}\,dt,
\qquad I(t)=\int(\partial_t\log p_t)^2p_t.
\]

The ordinary Fisher–Rao length is twice this. For any differentiable density path,
\(\arccos A(P_0,P_1)\le\mathscr L\), where \(A=\int\sqrt{p_0p_1}\). Consequently \(A\ge\cos\mathscr L\) when \(\mathscr L<\pi/2\).

Take the *chosen Gaussian covariance path*

\[
 m_t=m_0+t\delta m,\qquad
 C_t=C_0^{1/2}(I+tE)C_0^{1/2},
 \quad E=C_0^{-1/2}C_1C_0^{-1/2}-I.
\]

Let \(v=C_0^{-1/2}\delta m\), \(q=\|E\|_{op}<1\), and \(\eta=\|E\|_{HS}\). Differentiating the density and taking centered Gaussian second and fourth moments gives exactly

\[
 I(t)=v^T(I+tE)^{-1}v+
 \frac12\operatorname{tr}\big[E^2(I+tE)^{-2}\big]. \tag{GA2.1}
\]

The mixed centered cubic moment vanishes. The quadratic-form variance is twice its covariance-weighted squared trace, which gives the factor one half. Thus

\[
 \mathscr L\le
 \frac{\|v\|}{2\sqrt{1-q}}+
 \frac{\eta}{2\sqrt2(1-q)}. \tag{GA2.2}
\]

A slightly sharper integrated bound is

\[
 \mathscr L\le
 \|v\|\frac{1-\sqrt{1-q}}q+
 \frac{\eta}{2\sqrt2q}\log\frac1{1-q}. \tag{GA2.3}
\]

Both have the continuous \(q=0\) limits. These bounds are dimension independent once \(q,\eta,v\) are controlled uniformly.

## A checkable elliptic sufficient condition

Let \(N\) index a common finite Galerkin space on the rescaled interior window. Suppose

\[
 C_{0,N}=g^2r^2\widehat C_N,\quad
 C_{1,N}-C_{0,N}=g^2r^2\alpha^2 K_N,
 \quad r=\alpha L,
\]

with a positive auxiliary operator \(A_N\ge I\) and constants independent of \(N,g,r\) such that

\[
 \widehat C_N\succeq c A_N^{-1},\qquad
 K_N=A_N^{-3/2}B_NA_N^{-3/2},\qquad
 \|B_N\|_{op}\le M,\qquad
 \operatorname{tr}A_N^{-4}\le S_4<\infty. \tag{GA2.4}
\]

Then, setting \(b=\alpha^2M/c\),

\[
 q\le b,\qquad \eta\le b\sqrt{S_4}.
\]

Indeed \(S_N=\widehat C_N^{-1/2}A_N^{-1/2}\) has norm at most \(c^{-1/2}\), and

\[
 E_N=\alpha^2 S_N A_N^{-1}B_NA_N^{-1}S_N^*.
\]

Schatten Hölder yields \(\|A_N^{-1}B_NA_N^{-1}\|_{HS}\le M\|A_N^{-1}\|_{S_4}^2\le M\sqrt{S_4}\). This proves the estimates. If means agree and \(b<1\),

\[
 \boxed{\mathscr L_N\le\frac{b\sqrt{S_4}}{2\sqrt2(1-b)}.} \tag{GA2.5}
\]

In particular, a fully explicit sufficient condition for \(\mathscr L_N<\pi/2\) is

\[
 \boxed{\alpha^2<\frac cM\frac{\sqrt2\pi}{\sqrt{S_4}+\sqrt2\pi}.} \tag{GA2.6}
\]

This is a conditional Gaussian local screening lemma, uniform in cutoff and common coupling. Its constants must be established for the actual operator under study.

### Four-dimensional exact model certificate

On the unit four-torus use \(A e_k=(1+|k|^2)e_k\), \(k\in\mathbb Z^4\). Then \(S_4=\sum_k(1+|k|^2)^{-4}<\infty\). Truncating at \(\|k\|_\infty\le m\), the omitted tail is bounded by \(20/m^4\): the shell has \(64n^3+16n\) points, so its contribution is at most \(80n^{-5}\), and the integral test applies. Every retained term and this tail bound are rational. The included script records this exact certificate. This auxiliary model has a positive reference mode; it is not an ungauge-fixed massless Wilson field.

### Why the factors of r and g cancel

In four dimensions a Green *kernel* of size \(r^{-2}\widehat G\) represents an \(L^2\) covariance *operator* of size \(r^2\widehat C\) after unitary rescaling: the integration Jacobian supplies \(r^4\). A smooth kernel perturbation of size \(L^{-2}\) represents \(r^4L^{-2}K=\alpha^2r^2K\). Common \(g^2\) then cancels from the relative covariance. Confusing kernel and operator scaling is avoidable by this rescaling.

## Boundary, gauge, and zero-mode debt

The factorization in (GA2.4) includes boundary compatibility; “K is smooth” is not a replacement. For example, a kernel with nonzero boundary trace need not lie in powers of a Dirichlet operator's domain. A suitable extension/form domain or an explicit relative operator estimate is required. Restricting a periodic field and imposing Dirichlet data on the small window are different constructions.

To invoke a continuum Gaussian equivalence result one must additionally exhibit a common distribution space, common Cameron–Martin ranges, a Cameron–Martin mean difference, and the relative Hilbert–Schmidt condition. A four-dimensional free field is normally distribution valued; its covariance is not trace class on bare L2. Compatible finite Galerkin certificates avoid pretending otherwise. Massless periodic zero modes, toron integration, gauge fixing/Jacobians, and the twisted operator's absence of zero modes must be resolved before choosing a common comparison. The inequalities do not resolve those issues.

## U(1) comparison and the path trap

For a fixed-covariance Gaussian mean shift with covariance \(e^2C_*\),

\[
 \mathscr L_{\rm linear\ mean}=\frac{\|C_*^{-1/2}\delta m\|}{2e},
 \quad A=\exp\!\left[-\frac{\|C_*^{-1/2}\delta m\|^2}{8e^2}\right].
\]

If a Maxwell curvature observable has a *proved* Cameron–Martin cost \(\|C_*^{-1/2}\delta m\|^2=c\alpha^4\), the claimed \(\alpha^2/e\) length follows for this path. Its endpoint spherical angle tends to \(\pi/2\); that angle does not diverge. Only the specified Gaussian path length diverges.

Even equal endpoints can have arbitrarily long paths: \(P_t=N(M\sin(2\pi nt),1)\) has \(P_0=P_1\) but \(\mathscr L=2Mn\). Hence a small endpoint covariance difference cannot bound the Fisher length of the actual Wilson seam interpolation. Replacing that path requires either an admissible actual-law interpolation or direct endpoint comparison with all errors paid.

## Wilson lift still open

Required inputs are: a source-preserving local Gaussian approximation to both actual laws; common treatment of toron/gauge modes; cutoff-uniform constants in (GA2.4); non-Gaussian remainder control in affinity rather than an absolute free-energy expansion; and class-prior/conditional-interface estimates. Local flatness of classical configurations proves none of these quantitative measure statements by itself.

Sources: https://arxiv.org/pdf/2306.01278 ; https://www.mdpi.com/1099-4300/22/4/404 ; https://arxiv.org/html/2307.15548v2 . Source scope: Gaussian geometry and scalar Gaussian boundary analysis, not a four-dimensional Yang–Mills dynamical theorem.
