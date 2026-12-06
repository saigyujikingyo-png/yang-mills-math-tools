# Compact holonomy coercivity and two-law boundary errors

The following finite-lattice arguments use the actual group-valued links and the original normalized transfer. The holonomy estimate is conditional on a measurable geometric inequality. The bridge estimate pays the high total magnetic action exception in COL-97 using a proved operator bound from the earlier project round.

## 1. A nonlinear edge estimate for a measured holonomy floor

Consider an ordinary or magnetically twisted SU(2) Wilson configuration on two adjacent compact (N\times N) fibers, (N\ge2). Use fixed gauges on the two fibers. In a probabilistic application these gauges must be determined by the declared fiber data. Write \(A^L_\nu(y),A^R_\nu(y)\) for their compact links, \(U(y)\) for the links between them, and \(S_e\) for the sum of the mixed Wilson plaquette terms, with the magnetic twist entirely in the compact plane. Use Euclidean unit quaternion norm. Set \(M=\sum_{y,\nu}|A^L_\nu(y)-A^R_\nu(y)|^2\) and denote by \(H_\nu(y)\) the left-fiber holonomy of the full positive period loop starting at \(y\). Define

\[
G_y=\sum_{\nu=3,4}(I-\operatorname{Ad}H_\nu(y))^*(I-\operatorname{Ad}H_\nu(y)),\qquad \gamma_y=\lambda_{\min}(G_y).
\]

This number is fiber-gauge invariant. For imaginary parts \(a,b\in\mathbb R^3\) of the two holonomies, \(s=|a|^2+|b|^2\), direct quaternion multiplication gives

\[
G_y=4(sI-aa^\top-bb^\top),\qquad
\gamma_y=2\bigl(s-\sqrt{s^2-4|a\times b|^2}\bigr)\ge \frac{4|a\times b|^2}{s}\quad(s>0).
\]

If (s=0), set \(\gamma_y=0\). Choose a common sign \(\eta\in\{\pm1\}\) so the average real part of \(u(y)=\eta U(y)\) is nonnegative. Let \(Q_e=\sum_y|\log u(y)|^2\) with principal SU(2) angle norm. At the point \(u=-1\) use the angle norm \(\pi\).

If \(\gamma_y\ge\gamma>0\) at every \(y\), then

\[
Q_e\le \frac{\pi^2N^2}{\gamma}(2S_e+M).
\tag{1}
\]

For \(M=0\) the sharper \(Q_e\le\pi^2N^2 S_e/\gamma\) holds. More generally, if at least a fraction \(\theta>0\) of the compact sites have \(\gamma_y\ge\gamma>0\), replace \(1/\gamma\) in these estimates by

\[
C_{\theta,\gamma}=\frac{2}{\theta\gamma}+\frac{1+2/\theta}{16}.
\tag{2}
\]

**Proof.** Let \(D_A\) denote the left adjoint difference \(v(y)-\operatorname{Ad}_{A^L_\nu(y)}v(y+\hat\nu)\). This acts as the ordinary difference on real parts. For an imaginary field (w), telescope \(N\) transported differences around a period loop and apply Cauchy–Schwarz. Summing starting sites gives

\[
\sum_y\sum_\nu|(I-\operatorname{Ad}H_\nu(y))w(y)|^2\le N^2\|D_Aw\|^2.
\tag{3}
\]

Indeed each oriented compact edge in direction \(\nu\) appears in exactly \(N\) of the corresponding loops and transported norms are unchanged. For the partial guard use \(v=|w|\), \(\bar v\) its average, and \(G=\{y:\gamma_y\ge\gamma\}\). Scalar periodic Fourier modes give \(\|v-\bar v\|^2\le(N^2/16)\|D_A w\|^2\), since \(|,|w(y)|-|w(y+\hat\nu)|,|\le|(D_Aw)(y,\nu)|\) and \(4\sin^2(\pi/N)\ge16/N^2\). On \(G\), \(\bar v^2\le 2 v(y)^2+2(v(y)-\bar v)^2\). Sum and use \(|G|\ge\theta N^2\) together with (3), obtaining \(\|w\|^2\le N^2 C_{\theta,\gamma}\|D_Aw\|^2\). The all-site bound follows directly from (3).

Write \(u(y)=r(y)+w(y)\) and \(\alpha=N^{-2}\sum_y r(y)\in[0,1]\). Then

\[
\sum_y|u(y)-1|^2=2N^2(1-\alpha)
\le 2N^2(1-\alpha^2)
=2\|r-\alpha\|^2+2\|w\|^2.
\]

Scalar periodic Poincaré and \(\gamma\le4\) finish the chord estimate \(\sum_y|u(y)-1|^2\le2N^2\|D_Au\|^2/\gamma\). The same applies to (2) since \(C_{\theta,\gamma}\ge1/16\). The log length is at most \(\pi/2\) times the chord. Finally \(2S_e=\sum_{y,\nu}|u(y)A^R_\nu(y)-A^L_\nu(y)u(y+\hat\nu)|^2\). Difference from using \(A^L_\nu(y)\) in both places has squared norm \(M\). The triangle inequality gives \(\|D_Au\|^2\le(\sqrt{2S_e}+\sqrt M)^2\le2(2S_e+M)\), with equality to \(2S_e\) when \(M=0\). This proves (1)–(2). The eigenvalue formula follows from the two nonzero eigenvalues of \(aa^\top+bb^\top\), whose sum is \(s\) and product is \( |a\times b|^2\).

### Twisted and untwisted controls

For the flat twisted seam connection, the two holonomy axes are orthogonal with unit imaginary parts at every site, so \(\gamma_y=4\); reference spectral analysis gives the sharper Fourier eigenvalue \(4\sin^2(\pi/(2N))\). Formula (1) is nonlinear in the base links and still valid when the based holonomies are sufficiently noncommuting, with a separate cost for the mismatch of compact fiber connections.

Misumi's Appendix A, (A12)–(A14), gives an exact twisted Cartan exception. In angle units \(\pi\), the links are
\[
a_3(i,j)={\bf1}_{i=N-1}(\alpha_3-j/N),\qquad
a_4(i,j)=i/N^2+\alpha_4{\bf1}_{j=N-1}.
\]
Here \(\alpha_3,\alpha_4\in(0,1)\) are fixed and link matrices are \(e^{i\pi a_\nu\sigma_3}\). The oriented plaquette angle in units \(\pi\) is \(1/N^2\) away from the corner and \(1/N^2-1\) at the corner. The prescribed negative sign at the corner makes all signed values equal. Take the two fibers identical and \(U(y)=e^{i\pi\sigma_3/3}\) for every \(y\). Then \(M=S_e=0\), \(\gamma_y=0\), and \(Q_e=N^2\pi^2/9\). Each fiber has \(S_x=N^2(1-\cos(\pi/N^2))\le\pi^2/(2N^2)\), hence \(Q_e/(S_x+S_{x'}+S_e)\ge N^4/9\). A perturbation of one holonomy axis on both identical fibers enters the paper's nondegenerate gauge-frame domain while preserving the ratio up to arbitrarily small relative error at any fixed \(N\). Conjugating both fibers by the same frame preserves the base-link angle and trace, and the Wilson actions are continuous. Even on a full base rectangle the example can use the same constant Cartan link in one direction and identity in the other, so the base plaquettes cost zero.

In the zero-flux ordinary theory, choose constant commuting compact Cartan links on two identical fibers and the same noncentral \(U(y)\). Now \(S_x=S_{x'}=S_e=M=0\) and \(Q_e>0\). The based holonomies have a common adjoint fixed direction. This explicitly tests any attempt to infer an absolute quadratic edge penalty from the ordinary Wilson action by retaining only a common center sign.

Applying (1) in the ordinary problem requires a bound on the fraction of compact sites with a usable holonomy floor and a bound on \(M\) in the same transported coordinates. Both requirements concern the relevant two boundary laws and admissible volumes. The deterministic examples do not decide their probabilities or the ordinary transfer gap.

## 2. Pass the genuine Wilson high-field norm to the boundary-tilted law

Let \(P\) be the actual ground-normalized reversible transfer, \(\mu\) its stationary path law on \( [-m,m]\), and \(f\ge0\) with \(\|f\|_2=1\). Set \(c=\langle f,P^{2m}f\rangle>0\) and \(d\nu_{\rm bd}=f(X_{-m})f(X_m)d\mu/c\). For a slice event \(B\), and \(-m<t<m\), the Markov property and reversibility give

\[
c\nu_{\rm bd}(X_t\in B)=\langle P^{m+t}f,{\bf1}_B P^{m-t}f\rangle
\le \|{\bf1}_BP^{m+t}\|\,\|{\bf1}_BP^{m-t}\|.
\tag{4}
\]

For example, the previous project proof establishes \(\|{\bf1}_{B_u}P^b\|\le\kappa\) for all integers \(b\ge1\) and \(B_u=\{\mathcal V\ge u n_s\}\), where \(n_s\) counts spatial links, \(\mathcal V\) is the original total spatial plaquette energy, \(\kappa=e^{-n_s(\beta u/2-A_0)}\), and \(A_0=10+\log48\). On \(K\) interior slices, the union has \(\mu\)-probability at most \(K\kappa^2\) by taking \(f=1\), and \(\nu_{\rm bd}\)-probability at most \(2K\kappa^2\) when \(c\ge1/2\). This high total magnetic action test leaves low-action holonomy exceptions of §1 unpriced. [Pinned project proof, §§1–2 and (10)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/128b02f6eb548897ac61da12434bedba21ef8d37/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/gccr-response-2026-12-05/root/PROOF.md)

The need for an operator bound can be checked exactly. On two states with \(\pi(B)=p\in(0,1/2]\), let \(P=\rho I+(1-\rho)\Pi\), \(0<\rho<1\), where \(\Pi\) projects onto constants. Set \(f={\bf1}_B/\sqrt p\). Then \(\langle f,1\rangle=\sqrt p\), \(c=p+(1-p)\rho^{2m}\), and

\[
\nu_{\rm bd}(X_0\in B)=\frac{[p+(1-p)\rho^m]^2}{p+(1-p)\rho^{2m}},\qquad
\|{\bf1}_BP^b\|^2=p+(1-p)\rho^{2b}.
\]

This is a positive reversible chain with strictly positive transitions. At fixed \(m\), \(\rho\uparrow1\) makes the tilted probability tend to one even for arbitrarily small \(p\); \(c\) eventually exceeds \(1/2\). The same tests apply along growing buffers when \(m(1-\rho)\to0\).

## 3. Relative-density normalization on a common good set

Let \(\mu_i=\rho_i\,d\xi/Z_i\), where the densities are positive and integrable on a measurable set \(G\) with \(\mu_i(G^c)\le\delta_i<1\). Suppose \(\log(\rho_2/\rho_1)\) lies in an interval of length \(2\varepsilon\) on \(G\). Then, for \(\delta=\max(\delta_1,\delta_2)\),

\[
\|\mu_1-\mu_2\|_{\rm TV}\le \delta+(1-\delta)\tanh(\varepsilon/2).
\tag{5}
\]

To see this, under \(\mu_1(\cdot\mid G)\) let \(R=\rho_2/\rho_1\in[l,h]\), \(z=\mathbb E R\). The secant bound on \((R-z)_+\) shows conditional TV at most \((h-z)(z-l)/(z(h-l))\). Maximizing over \(z\) at \(\sqrt{lh}\) gives \( (\sqrt h-\sqrt l)/(\sqrt h+\sqrt l)\le\tanh(\varepsilon/2)\). The two conditional laws on \(G\) share at least \(1-\tanh(\varepsilon/2)\) mass. Multiplying by \(\min_i\mu_i(G)\ge1-\delta\) bounds the common mass of the full laws. If \(l=h\), the conditional laws agree. The bound is sharp as a function of \(\delta,\varepsilon\), using equal disjoint exterior masses and endpoints of the ratio interval on \(G\).

For COL-97, \(G\) can first be a full inner slab event with the high-field exception paid by (4). If an application compares full-window densities, use (5) there and push forward by the original observation \(B\). If it compares exact pushforwards of window laws restricted to \(G\), normalize those restricted laws and charge the missing mass from (4). For example, \(\delta\le1/32\) and \(\varepsilon\le1/8\) give TV at most \(3/32\) using \(\tanh x\le x\). In either form, actual retained density oscillation must still be proved on the common good part. Membership in the complement of the total magnetic action event provides no direct likelihood-ratio bound for a low-field collective mode.
