# Wilson source compression and conditional small-radius bounds

The exact ordinary Wilson transfer gives a finite source compression with a controlled omitted block. A separate consequence of Wilson locality bounds small signal radii under the true posterior, including under a source-gradient weight. Both statements hold at arbitrary finite coupling. The collective signed margin along the weak-coupling trajectory is still an input.

## 1. Signed response on the physical source space

Let \(\mathcal H\) be the centered gauge-invariant subspace of \(L^2(\pi_\beta)\), where \(\pi_\beta=\psi_\beta^2\,dx\) and \(\psi_\beta\) is the unit Perron vector. Multiplication by \(\psi_\beta\) conjugates the physical transfer \(P\) to \(T_\beta/\lambda_0\), where \(T_\beta=M_\beta K_\beta M_\beta\), \(M_\beta=\exp(\beta P_{\rm sp}/2)\) and \(K_\beta(x,y)=\exp(\beta x\cdot y)\). Put \(D_1=I-P\), \(d(w)=\langle w,D_1w\rangle\).

Use the same \(S=X+Y\), \(Z_t=tS+B_t\), \(W_+=(w(X)+w(Y))/2\), and swap-equivariant terminal augmentation \(H\) from the preceding signed proof. Let \(\mathcal K_t w=\mathbb E[w(X)\mid Z_t]\). Introduce the actual response maps \(\mathsf F_t,\mathsf D_t\) into the spaces of square-integrable vector fields on the observation law:
\[
 \|\mathsf F_tw\|^2
 =\mathbb E\|T_w H_F\|_{\rm HS}^2+384(1+\delta) B_N,\qquad
 \|\mathsf D_tw\|^2=2\Delta_{\rm orb}.
\]
Suitable features are \(\operatorname{vec}((S-\mu)(S-\mu)^*H_F)\), \(\sqrt{384(1+\delta)}\,\operatorname{vec}(\Pi_N Q_H)\), and \(\sqrt2\,\bar A^{1/2}(S-\mu)\), centered under \(Z_t\), where \(\mu=\mathbb E[S\mid Z_t]\). These features respond to \(w(X)\) by the stated covariances. Swap symmetry identifies those responses with the responses to \(W_+\).

The exact symmetric residual variance form is
\[
 \langle w,\mathsf V_t w\rangle=V_+(t),\qquad
 \mathsf V_t=\tfrac12(I+P)-\mathcal K_t^*\mathcal K_t .
 \tag{1}
\]
This follows from \(\mathbb E|W_+|^2=\langle w,(I+P)w\rangle/2\) and the common conditional mean \(\mathcal K_t w\). For \(A>0\), a price \(\lambda\ge0\), a specified band parameter \(0\le\varepsilon<1\), and a multiplier \(\nu\ge0\), define
\[
 \mathsf M_t=A^2\mathsf V_t+\mathsf D_t^*\mathsf D_t-\mathsf F_t^*\mathsf F_t+
       \lambda D_1+\nu(D_1-\varepsilon I).
 \tag{2}
\]
Positivity implies the signed response inequality with additional \(\lambda d(w)\) on every \(w\) with \(d(w)\le\varepsilon\|w\|^2\). States in the spectral band \(H_{\rm phys}\le E_0\) satisfy this constraint with \(\varepsilon=1-e^{-a E_0}\). With \(\nu=0\) the certificate applies to the full source space.

At fixed finite volume, coupling and positive time, \(\mathcal K_t,\mathsf F_t,\mathsf D_t\) are Hilbert–Schmidt. Write \(y=Z_t/\sqrt t\), let \(\gamma\) be standard Gaussian, and let \(L(y\mid x)\), \(L(y)\) be the observation likelihoods relative to \(\gamma\) conditional on \(X=x\) and unconditionally. With \(b=2\sqrt{tN_\ell}\), \(N_\ell\) the number of spatial links,
\[
 e^{-b|y|-b^2/2}\le L(y\mid x),L(y)\le e^{b|y|}.
\]
For a bounded centered feature \(\phi\), the response kernel with respect to \(\pi_\beta(dx)\) is \(k_\phi(y,x)=L(y\mid x)\mathbb E[\phi\mid X=x,y]/L(y)\). Its squared norm in the Hilbert–Schmidt integral with measure \(L(y)\gamma(dy)\pi_\beta(dx)\) admits the Gaussian envelope \(\|\phi\|_\infty^2 e^{3b|y|+b^2/2}\) against \(\gamma(dy)\pi_\beta(dx)\). The same argument applies to \(\mathcal K_t\) with \(\phi=1\). All feature norms have finite bounds at fixed volume by bounded \(S,Q_H\) and the projection norm bounds. The physical source restriction is an orthogonal projection in the source variable and decreases the Hilbert–Schmidt norm. These statements and the block estimates below apply to complex sources with adjoints.

## 2. Omitted-source control from the ordinary Wilson kernel

The finite-rank kernel
\[
 K_{\beta,m}(x,y)=\prod_e\sum_{j=0}^{m}\frac{\beta^j}{j!}(x_e\cdot y_e)^j
\]
uses scalar products of tensor powers of the link quaternions. Every product of powers is PSD, and the series converges in trace norm after multiplying by \(M_\beta\) on each side: each positive term contributes its diagonal integral to the trace, and the sum of those integrals is finite. Thus \(0\preceq T_{\beta,m}\preceq T_\beta\). Write \(s_m(\beta)=\sum_{j=0}^m\beta^j/j!\), \(N_p\) for the number of spatial plaquettes, and \(Z_4(\beta)=\int_{S^3}e^{\beta q_0}dq\) with probability Haar. The Rayleigh quotient of \(1\) gives \(\lambda_0\ge e^{-\beta N_p}Z_4(\beta)^{N_\ell}\). The trace of the positive remainder is the integral of \(M_\beta(x)^2[e^{\beta N_\ell}-s_m(\beta)^{N_\ell}]\). Hence
\[
 \left\|(T_\beta-T_{\beta,m})/\lambda_0\right\|\le
 \eta_m:=
 e^{2\beta N_p}\left(\frac{e^\beta}{Z_4(\beta)}\right)^{N_\ell}
 \big[1-(e^{-\beta}s_m(\beta))^{N_\ell}\big].
 \tag{3}
\]
The bracket is no larger than \(N_\ell\beta^{m+1}/(m+1)!\) by Taylor's remainder. The bound can be expensive in volume, but converges at every fixed box and coupling.

In the Haar representation let \(\mathcal R_m\) be the span of \(M_\beta\) times products of per-link polynomials of degree at most \(m\), projected onto gauge-invariant functions and then off \(\psi_\beta\). Transport it to \(\mathcal H\) and denote its complement by \(\mathcal O_m\). Simultaneous gauge transformations preserve each link scalar product and \(M_\beta\). Here compression means the bilateral operator \(Q_{\mathrm{phys},0}T_{\beta,m}Q_{\mathrm{phys},0}\), where \(Q_{\mathrm{phys},0}\) projects onto gauge-invariant vectors orthogonal to the true Perron vector. The uncompressed cutoff need not preserve that orthogonal complement. The compressed operator has range in \(\mathcal R_m\), and thus
\[
 \|P_{\mathcal O\mathcal O}\|,\quad \|P_{\mathcal O\mathcal R}\|\le\eta_m .
 \tag{4}
\]
Products of link polynomials are dense, multiplication by \(M_\beta\) is invertible at fixed volume, and the physical and vacuum projections preserve density in their range. Hence \(\Pi_{\mathcal R_m}\to I\) strongly in \(\mathcal H\). Nothing in (3)–(4) uses a nonvacuum spectral gap.

Put \(a_0=A^2/2+\lambda+\nu(1-\varepsilon)>0\) and \(c=A^2/2-\lambda-\nu\). Equations (1)–(2) give
\[
 \mathsf M_t=a_0 I+cP-A^2\mathcal K_t^*\mathcal K_t+\mathsf D_t^*\mathsf D_t-\mathsf F_t^*\mathsf F_t .
\]
Use \(k_o,f_o,d_o\) as upper bounds on the norms of \(\mathcal K_t,\mathsf F_t,\mathsf D_t\) restricted to \(\mathcal O_m\), and \(k_r,f_r,d_r\) for their restrictions to \(\mathcal R_m\). Retained norms follow from finite response Gram matrices. For a kernel \(k_\phi\), an omitted norm bound is the square root of
\[
 \int\big\|(\Pi_{\mathcal H}-\Pi_{\mathcal R_m})k_\phi(y,\cdot)\big\|_{L^2(\pi_\beta)}^2
                           L(y)\gamma(dy).
 \tag{5}
\]
This is the full physical Hilbert–Schmidt integral minus the squared response norms on a retained orthonormal list. Using the full physical projection in the first integral ensures that the bound tends to zero by the strong convergence and the envelope from §1.

Set
\[
 m_0=a_0-|c|\eta_m-A^2k_o^2-f_o^2,\qquad
 b_0=|c|\eta_m+A^2 k_ok_r+d_od_r+f_of_r .
\]
Then \(\mathsf M_{\mathcal O\mathcal O}\succeq m_0I\) and \(\|\mathsf M_{\mathcal O\mathcal R}\|\le b_0\). The finite sufficient criterion is
\[
 \boxed{m_0>0,\qquad
    \mathsf M_{\mathcal R\mathcal R}\succeq (b_0^2/m_0) I_{\mathcal R}.}
 \tag{6}
\]
Indeed the true correction is \(\mathsf M_{\mathcal R\mathcal O}\mathsf M_{\mathcal O\mathcal O}^{-1}\mathsf M_{\mathcal O\mathcal R}\). If the cross block is enclosed directionally, its Gram divided by \(m_0\) is enough. A retained source satisfying the band constraint and violating the original response inequality with price \(\lambda\) is a failure witness. Failure of a particular multiplier or an unresolved finite margin alone is not such a witness.

The scalar essential floor persists at \(\lambda=\nu=0\). The omitted-source bounds tend to zero at every fixed box and positive time with any fixed price. If the full form has a strict positive lower margin, (6) will verify it at sufficiently large cutoff given exact enclosures. This assertion supplies a finite-volume extension to all admissible physical sources, while a uniformly positive retained margin, time interval enclosures and bounds scalable to increasing boxes remain to be established.

### Time intervals and finite-volume inputs

At fixed box the omitted norms may also be made small uniformly on a compact interval of positive precisions, including its endpoint \(t=\beta\). Identify each output space with the fixed Gaussian \(L^2(\gamma)\) by multiplying by \(\sqrt{L(y)}\). For the scalar predictor and the first tensor block, continuity in \(t\) of their kernels follows by using \(Z_t=\sqrt t\,y\), bounded \(S\), and the scale invariance \(H_F(\sqrt t\,y)=H_F(y)\). For the orbit covariance, at each fixed signal shape its conditional orbit integrals are continuous in \(z\) by boundedness of the orbit. Averaging them under the current posterior and taking the PSD square root preserves continuity. For the terminal feature use the same hidden path and auxiliary draws and write
\[
 Z_\beta=\sqrt t\,y+(\beta-t)S+\sqrt{\beta-t}\,G',
\]
with independent standard Gaussian \(G'\) under the conditional draw given \(S,Z_t\). The original magnetic auxiliary draws depend on the central pair, and the product conditional moments defining \(Q_H\) are continuous in \(Z_\beta\) by their bounded single-link integrals. The same statement applies on each of the two orientation branches. Conditional expectations at given \(X,y\) can therefore be written over a fixed law given \(X\), with the continuous observation likelihood as a weight. Dominated convergence with the uniform Gaussian envelope from §1 gives Hilbert–Schmidt continuity for all three response maps. Their images over a compact interval are compact in Hilbert–Schmidt norm. Strong convergence of the retained projections then gives uniform omitted-kernel convergence by a finite-net argument. Checking a finite time mesh quantitatively still requires enclosing the moments or an explicit interval error.

Neither an input Perron gap bound nor the desired continuum estimate is required to enclose the vacuum at a particular finite box. For instance the absolute operator remainder \(\delta_m=\operatorname{tr}(T_\beta-T_{\beta,m})\) and the top two eigenvalues \(\widehat\lambda_1,\widehat\lambda_2\) of the finite cutoff give a checkable sufficient separation \(\widehat\lambda_1>\widehat\lambda_2+\delta_m\). The residual of a unit top cutoff vector in the original operator is at most \(\delta_m\); its norm orthogonal to the true vacuum is at most \(\delta_m/(\widehat\lambda_1-\widehat\lambda_2-\delta_m)\) by the spectral theorem. This uses only a finite-box enclosure that can be tightened as the cutoff grows. Computing the signed response and residual integrals on the actual joint law remains necessary.

### Exact loss-priced source lift

If \(\eta_m<1\), define
\[
 L=(I-P_{\mathcal O\mathcal O})^{-1}P_{\mathcal O\mathcal R},\qquad Jr=r+Lr .
\]
The inverse has a Neumann series. Keeping powers \(0\) through \(n\) leaves an error on \(L\) bounded by \(\eta_m^{n+2}/(1-\eta_m)\). Writing \(w=Jr+e\) with \(r=\Pi_\mathcal Rw\), \(e\in\mathcal O_m\), yields the exact loss identity
\[
 d(w)=d(Jr)+\langle e,(D_1)_{\mathcal O\mathcal O}e\rangle,\qquad
 \|e\|^2\le d(w)/(1-\eta_m).
 \tag{7}
\]
The defining equation makes \((D_1)_{\mathcal O}\,J=0\). This removes both physical loss cross terms in (2) when computing \(\Pi_{\mathcal O}\mathsf M_tJ\). The omitted diagonal block is unchanged, so (6) can instead use the retained lifted block \(J^*\mathsf M_tJ\) and its cross bound. A bare estimate proportional to \(\sqrt{d(w)}\|w\|\) for the remaining signed cross term would not have a usable price when \(V_+\) is small.

If the certificate is verified for the required sources and times, its additional \(\lambda d(w)\) gives \(\lambda q\) in the scalar comparison, \(q=d/V_+\). The previous comparison prices it by \(\lambda/A^2\). The capped integral comparison in the accompanying root note also accepts time-dependent prices and charges only logarithmically in their integrated size when that size is large. The direct finite physical-rate test still requires \(J_{\rm clock}\le\log(1/a)+C\). A strict smaller leading slope serves as a contradiction on a specified candidate low-energy band.

## 3. An actual conditional small-radius bound at arbitrary coupling

Condition on the complete two-slice exterior of a spatial link \(e\) and on \(Z_t=z\). The nearest outer time slices and all other links on the two central slices suffice. The ordinary finite-range Wilson specification and the exact observation likelihood give the pair density on \(x,y\in S^3\) proportional to
\[
 \exp\{(z_e+h_x)\cdot x+(z_e+h_y)\cdot y+\kappa x\cdot y\},
 \qquad \kappa=\beta-t\ge0,\qquad |h_x|,|h_y|\le5\beta .
 \tag{8}
\]
There are four spatial staples and one fixed outer temporal neighbor per central link, under the preceding nondegenerate incidence convention. The same conditional law follows directly from the stationary transfer cylinder with two exterior neighbor slices. Its finite-box Perron boundary factors depend only on the exterior.

Under product Haar let \(r=|x+y|\), \(x+y=ru\) and \(x-y=\sqrt{4-r^2}\,v\). The frame \((u,v)\) is orthonormal and Haar independently of \(r\) by simultaneous rotational invariance. The density of \(r\in(0,2)\) is \(\pi^{-1}r^2\sqrt{4-r^2}\), by the density \((2/\pi)\sqrt{1-q^2}\) of \(q=x\cdot y=r^2/2-1\). Conditional on \(v\), \(u\) is uniform on the perpendicular \(S^2\). Let \(\bar h=z_e+(h_x+h_y)/2\), \(\widehat h=(h_x-h_y)/2\) and \(B=5\beta\). Integrating \(u\), the additional radial factors in (8) are
\[
 e^{\kappa r^2/2}Z_3(r|\bar h_{\perp v}|)
 e^{(\widehat h\cdot v)\sqrt{4-r^2}},
\]
where \(Z_3(k)=\int_{S^2}e^{k u_0}\,du\). The first two factors increase in \(r\). The relative third factor against \(e^{B\sqrt{4-r^2}}\) also increases, since \(\widehat h\cdot v-B\le0\). Consequently the conditional law at every \(v\) stochastically dominates the same scalar reference with density proportional to \(r^2\sqrt{4-r^2}e^{B\sqrt{4-r^2}}\). This follows from the nonpositive covariance of an increasing weight and a decreasing test function, using the two-copy identity for covariance. Integration in the tilted \(v\)-law preserves the comparison because the reference does not depend on \(v\).

For \(0<r<(1+B)^{-1/2}\), the reference density after removing \(e^{2B}\) is at least \(\sqrt3 e^{-1/2}r^2\), since \(B(2-\sqrt{4-r^2})\le Br^2/2\). Its numerator on \((0,\rho)\) is bounded by \(\int_0^\rho 2r^2\,dr\). Thus
\[
 \boxed{\Pr(|S_e|\le\rho\mid Z_t,\mathrm{ext}_e)
 \le\min\{1,C_0(1+5\beta)^{3/2}\rho^3\},\qquad C_0=2e^{1/2}/\sqrt3.}
 \tag{9}
\]
At \(t=0\) the same specification has no observation field. The bound is independent of \(z\), the exterior values and the box.

Iterate the full-complement comparison for \(k\) distinct links. Conditioning first on the exterior of the first link replaces its radius by an independent scalar reference in any bounded coordinatewise decreasing test. Repeating with each remaining link proves joint domination for all those tests conditional on \(Z_t\); no marginal independence is necessary. In particular, for \(R_C^2=\sum_{e\in C}|S_e|^2\) with \(|C|=k\),
\[
 \begin{aligned}
 \Pr(R_C\le\rho\mid Z_t)&\le
     \min\{1,C_0^k(1+5\beta)^{3k/2}\rho^{3k}\},\\
 \mathbb E[R_C^{-p}\mid Z_t]&\le
 \frac{3k}{3k-p} C_0^{p/3}(1+5\beta)^{p/2}\qquad(0<p<3k).
 \end{aligned}
 \tag{10}
\]
The moment follows by splitting the inverse-radius tail at \(C_0^{1/3}(1+5\beta)^{1/2}\). Six-link stars have exponent \(18\). The probability bound applies to observation-measurable thresholds. For any nonnegative \(Z_t\)-measurable star weights \(a_C(Z_t)\), it bounds the weighted expectation by multiplying the sum of those weights with the corresponding tail. In particular \(|c_C(Z_t)|^2\) is permitted without a volume factor.

Full-orbit degeneracy cannot be discarded by this conditional radius estimate. At fixed box and \(t>0\), take \(z_e=L\,1\) at every link, with \(1\) the identity quaternion. As \(L\to\infty\) the posterior concentrates on \(X=Y=\mathbf1\), since the linear likelihood has this unique maximum and the remaining prior is strictly positive on the compact box. All radii tend to \(2\) while \(D_S^*D_S\) approaches a matrix with the global \(SU(2)\) stabilizer in its kernel. Open neighborhoods of these observations show that the analogous bound on the full degeneracy event cannot hold uniformly in \(z\). Holonomy or weighted observation control needs separate input.

## 4. Price the local innovation of bounded bad features

Let \(\mathcal I\) be a spatial conflict color, \(\mathcal E\) its actual two-slice exterior and \(G=(\mathcal E,Z_t)\). Given \(G\), the central pairs of the color are independent by (8). For each link, let \(\varphi_e\) depend on that pair and the known conditioning variables, with vector norm at most \(b_*\) and support on \(|S_e|\le\rho\). Put \(\epsilon_\rho\) equal to the right side of (9). Then
\[
 \mathbb E\left\|\big(
  \mathbb E[\operatorname{Cov}(W_+,\varphi_e\mid G)\mid Z_t]\big)_{e\in\mathcal I}\right\|^2
 \le b_*^2\epsilon_\rho\,\mathbb E\operatorname{Var}(W_+\mid G)
 \le 2b_*^2\epsilon_\rho(1+83\beta)d(w).
 \tag{11}
\]
For the first inequality use conditional Cauchy–Schwarz and direct-sum duality. The variance of \(\sum_e a_e\cdot\varphi_e\) is at most \(b_*^2\epsilon_\rho\sum_e |a_e|^2\) because conditional variances add. Apply Jensen in \(G\) given \(Z_t\). For the second inequality, conditioning on \(Z_t\) decreases the integrated residual relative to \(\mathcal E\). Convexity and time reflection bound the symmetric source residual by the one for \(w(X)\). COL-15 prices the latter by \((1+83\beta)\langle w,(I-P^2)w\rangle\le2(1+83\beta)d(w)\). Taking \(\rho\le C_0^{-1/3}(1+5\beta)^{-1/2}(1+83\beta)^{-1/3}\) gives a common coefficient in (11).

A terminal version has no rare-event factor and no \(1+83\beta\) cost. Given \((H,Z_t)\), all link pairs are independent, and \(\mathbb E\operatorname{Var}(W_+\mid H)\le d(w)\) by PRE-01 and swap symmetry. Features on bounded local link sets with overlap graph of chromatic number at most \(q_*\) have an integrated squared innovation bound \(q_* b_*^2 d(w)\), for a uniform norm bound \(b_*\). Within each color disjoint-support variances add, then Cauchy–Schwarz across colors costs \(q_*\). Local indicators may be retained inside the features. In either version total covariance also includes the collective exterior response
\[
 \big(\operatorname{Cov}(\mathbb E[W_+\mid G],\mathbb E[\varphi_e\mid G]\mid Z_t)\big)_e
\]
or the corresponding term for \(H\). That term goes into the same collective response certificate with its cross blocks; (11) controls only the innovation.

## 5. Verification scope

Run **python3 -I -B check.py** to reproduce **CHECKS.json**. The finite controls are exact rational analogues for the residual variance identity, band penalty, truncated kernel, loss completion, Schur margin, scalar ordering, and the local-versus-exterior distinction. The continuous Wilson bounds and Hilbert–Schmidt extension are analytic. There are no sampled Wilson configurations, verified weak-coupling collective margins, or continuum matching claims in this note.
