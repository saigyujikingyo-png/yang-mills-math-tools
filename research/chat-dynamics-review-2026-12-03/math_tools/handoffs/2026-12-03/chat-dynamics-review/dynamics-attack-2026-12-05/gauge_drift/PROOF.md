# Real posterior quadratic-form control and the Ward cancellation defect

This continues the ordinary finite-space Wilson transfer of COL-21 and the signed production comparison at baseline 7293175197511c9c6cc0c0e85f9de14cf6e1044c. First, a high-temperature bound controls the **whole** source-relative mixed tensor in the actual Gaussian posterior, with no spatial-volume or \(1/t\) loss. Second, the explicit tilted orbit covariance pays part of the signed even-vertical Ward term for all couplings. Third, actual finite Wilson states give a nonzero initial full-vertical tensor while the full covariance drift tends to zero.

## 1. A volume-independent mixed-tensor estimate on a true Wilson parameter interval

Use the transfer convention
\[
T_\beta=M_\beta K_\beta M_\beta,\qquad
M_\beta(x)=e^{\beta P_{\rm sp}(x)/2},\qquad K_\beta(x,y)=e^{\beta x\cdot y},
\]
where \(P_{\rm sp}\) is the sum of spatial plaquette half traces. Take any of the finite periodic spatial boxes under consideration and \(0\le t\le\beta<1/14\). Here \(\beta\) is the bare Wilson parameter and \(t\) is the precision of the original observation \(Z_t=t(X+Y)+B_t\). Put \(\lambda=1-14\beta>0\). For the actual Perron pair posterior at every \(z\), with \(s_z=\mathbb E[S\mid Z_t=z]\), \(S=X+Y\), and any real symmetric matrix \(D\) on the full ordered ambient link-coordinate space, we prove
\[
\begin{aligned}
\operatorname{Cov}(S\mid Z_t=z)&\preceq (2\lambda)^{-1} I,\\
\operatorname{Var}\big((S-s_z)^{\mathsf T}D(S-s_z)\mid Z_t=z\big)
 &\le 8\lambda^{-2}\|D\|_{\rm HS}^2 .
\end{aligned}
\tag{1}
\]
At \(t=0\) the assertion uses \(Z_0=0\). The proof in fact gives the bound for every fixed external linear field \(z\), including the Gaussian observation values of arbitrarily large norm.

### Temporal segments and the 14 incidences

On times \(-m,\dots,m+1\), use the open chain with density proportional to the product of ordinary adjacent transfer kernels, with no extra boundary weight. Its central marginal before observation is proportional, as a Haar density, to
\[
(T_\beta^m{\bf 1})(x)\,T_\beta(x,y)\,(T_\beta^m{\bf 1})(y).
\]
In the posterior multiply by \(\exp[z\cdot(x+y)-t|x+y|^2/2]\). Thus the central electric coupling becomes \(\beta-t\). The linear field acts on individual central links, the endpoint time slices have half spatial plaquette coefficients, and every other nearest-time electric and spatial plaquette coefficient is at most \(\beta\). This realization of the posterior comes before a time-boundary limit.

The single-coordinate space is \(S^3\). For two individual space–time links \(i,j\), let \(n_{ij}\) count spatial plaquettes containing both links, plus one if the links have the same spatial label at adjacent times. Set \(n_{ii}=0\). By symmetry of the count and the four plaquettes touching any spatial link, both the row and column sums are bounded by
\[
4\cdot 3+2=14.
\]
Endpoint slices can reduce these numbers. If only exterior coordinate \(j\) changes, the exponent of the conditional density at \(i\) changes by a function \(D_{ij}\) of oscillation at most \(4\beta n_{ij}\). Each plaquette half trace and each electric scalar product belongs to \([-1,1]\). Interpolate the two conditional densities by adding \(sD_{ij}\), \(0\le s\le1\), to the first exponent. For every measurable event \(A\), its derivative in \(s\) is
\[
\operatorname{Cov}_s({\bf1}_A,D_{ij})
 =\Pr_s(A)\Pr_s(A^c)\big(\mathbb E_s[D_{ij}\mid A]-\mathbb E_s[D_{ij}\mid A^c]\big).
\]
Its absolute value is at most \(\operatorname{osc}(D_{ij})/4\). Taking the event supremum after integration gives a total-variation influence at most \(\beta n_{ij}\). More precisely, each affected action term is real-linear in the changed unit quaternion with coefficient norm at most \(\beta\) when all other links are fixed. Hence \(\operatorname{osc}(D_{ij})\le2\beta n_{ij}|q_j-q'_j|\). Both bounds are independent of the common single-link field, which cancels from the exponent difference.

Equip \(S^3\) with the normalized chord distance \(d(q,q')=|q-q'|/2\), which is a compatible bounded metric of diameter one. Its transport distance is bounded by total variation using a maximal coupling. The sharper oscillation estimate above therefore bounds the Dobrushin coefficient for this metric by \(\beta n_{ij}\). [Wu, Theorem 2.1](https://arxiv.org/abs/math/0611635) yields the heat-bath Poincaré estimate on the finite segment
\[
\operatorname{Var}_m F\le \lambda^{-1}\sum_i\mathbb E_m\operatorname{Var}_{m,i}F.
\tag{2}
\]
The Dobrushin matrix has row sums at most \(14\beta\), the metric is bounded, and the Dirichlet form on the right is for rate-one updates at each coordinate. The estimate can also be obtained in this setting without invoking infinite-volume dynamics. Update the same coordinate at rate one in both coupled processes and maximally couple the two conditional Haar densities. Given the current pair, the conditional probability of disagreement at an updated \(i\) is at most \(\sum_{j:\,x_j\ne y_j}\beta n_{ij}\), by the triangle inequality for total variation. Summing over updates gives differential contraction of the expected Hamming distance by \(-\lambda\) using the column bound. The maximal couplings are measurable using the common and residual parts of the continuous conditional densities. For bounded \(F\), the conditional means of \(F\) from any two initial states differ by at most \(2\|F\|_\infty N e^{-\lambda s}\) at heat-bath time \(s\), with \(N\) the number of segment coordinates. Integrating the second initial state against the stationary measure, this bounds the \(L^2\) norm of the centered semigroup on each bounded function. The self-adjoint spectral theorem excludes spectral mass below \(\lambda\) on the centered subspace, first for bounded functions and then by density. The finite prefactor \(N\) disappears from the spectral exponent. The generator's Dirichlet form is exactly the sum in (2).

### Linear and dense quadratic forms in the observed pair

For any fixed exterior configuration, the conditional \(q\in S^3\) at one link has density proportional to \(\exp(h\cdot q)\). Each plaquette and electric term involving that link is real-linear in \(q\) or its real-linear conjugate. Its covariance is at most \(I_4/4\) for every field \(h\). For a direct proof, put \(\rho(k)=Z_4'(k)/Z_4(k)\) for \(k=|h|\). The tangential and axial variances are \(\rho(k)/k\) and \(\rho'(k)\), respectively. The series coefficients \(a_j=1/[4^j j!(j+1)!]\) in \(Z_4(k)=\sum_{j\ge0}a_j k^{2j}\) give
\[
\frac{\rho(k)}{k}=
\frac{\sum_{j\ge0}a_j[2(j+2)]^{-1}k^{2j}}{\sum_{j\ge0}a_j k^{2j}}\le \frac14 .
\]
The ratio decreases in \(k\) because increasing \(k\) shifts the weights toward larger \(j\) and \([2(j+2)]^{-1}\) decreases. Equivalently its derivative with respect to \(\log k\) is the covariance of this decreasing sequence with \(2j\). Thus \(\rho'(k)\le\rho(k)/k\), with value \(1/4\) at \(k=0\).

On the finite segment \(a\cdot S\) depends only on the two central slices, where each central coordinate with spatial link \(e\) contributes single-link conditional variance at most \(\|a_e\|^2/4\). Inserting into (2) proves the first inequality of (1) with the finite-segment mean. For the second, set \(U=S-\mathbb E_m S\), \(F=U^{\mathsf T}D U\), and resample one central coordinate \(i\) with spatial label \(e\) independently conditional on the exterior. Use primes for resampled quantities. Only \(U_e\) changes, with \(\|U_e-U'_e\|\le2\). For symmetric \(D\),
\[
F-F'=(U_e-U'_e)^{\mathsf T}\big[(DU)_e+(DU')_e\big].
\]
The conditional half squared difference bound gives \(\operatorname{Var}_{m,i}F\le8\mathbb E_{m,i}\|(DU)_e\|^2\). Summing over the two copies of each spatial link gives \(16\mathbb E_m\|DU\|^2\). By the linear estimate \(\mathbb E_m\|DU\|^2\le\|D\|_{\rm HS}^2/(2\lambda)\). A second application of (2) proves the quadratic claim. The matrix \(D\) is arbitrary and can be dense. No maximum over individual coefficients enters.

### The actual Perron pair and the source-relative tensor

For every fixed spatial box, \(T_\beta\) is compact self-adjoint with a strictly positive kernel, a simple top eigenvalue \(\lambda_0\), and positive Perron vector \(\psi_\beta\). It is positive semidefinite by the ordinary Gaussian seam. Thus \(\lambda_0^{-m}T_\beta^m{\bf1}\to \langle{\bf1},\psi_\beta\rangle\psi_\beta\) in Haar \(L^2\) for unit \(\psi_\beta\). The finite-segment central densities converge in \(L^1(dx\,dy)\) after multiplication by \(T_\beta(x,y)\) and by the observation likelihood for the fixed \(z\). These factors are bounded at fixed box and \(z\), and products of the two rescaled boundary functions converge in \(L^1(dx\,dy)\) by \(L^2\) convergence. Normalizers converge to a positive limit. The limiting central posterior is exactly the original stationary pair tilted by the observation. Since \(S\) is bounded at fixed box, its means and both test variances converge. The two estimates (1) have no dependence on \(m\), on the box, or on \(z\), and carry to this limit.

For any actual source \(w\in L^2\) let \(v_w(t,z)=\operatorname{Var}(w\mid Z_t=z)\) and let \(T_w(t,z)\) denote the mixed posterior tensor. Centering \(w\) and applying conditional Cauchy–Schwarz against the quadratic observable in (1) gives
\[
|\langle D,T_w(t,z)\rangle|^2\le 8\lambda^{-2}\|D\|_{\rm HS}^2 v_w(t,z).
\]
Hilbert–Schmidt duality over all symmetric \(D\) yields \(\|T_w(t,z)\|_{\rm HS}^2\le8\lambda^{-2}v_w(t,z)\). For complex \(w\) apply the real bound to its real and imaginary parts and add. For a frozen source table the same estimate for every frozen coefficient vector gives the Gram inequality. Averaging proves
\[
\mathbb E\|T_w(t,Z_t)\|_{\rm HS}^2\le 8(1-14\beta)^{-2} V_w(t).
\tag{3}
\]
This controls the full horizontal projection and the masked actual \(T_w\) on the same interval. The previous exact sparse decomposition and the triangle inequality also give \(\sqrt{B_N(t)}\le \sqrt{8}\lambda^{-1}\sqrt{V_w(t)}+(1+2\sqrt{21})\sqrt\ell\) in the notation of the prior gauge audit.

For a centered unit physical source, apply the same pointwise estimate directly to \(W_+=(w(X)+w(Y))/2\). Swap symmetry gives its conditional mean \(h_t\), gradient \(c_t\), and tensor \(T_w\), so \(\mathbb E\|T_w\|_{\rm HS}^2\le 8\lambda^{-2} V_+(t)\). The linear covariance estimate likewise gives \(g=R/V_+\le 1/(2\lambda)\). Put \(A=\sqrt8/\lambda\). The swap Riccati equation then gives \(g'+g^2\le A^2\), with \(g(0)=0\) by gauge-center symmetry. Comparison with \(A\tanh(At)\) gives \(\exp(\int_0^\beta g)\le\cosh(A\beta)\) and hence
\[
d\ge \frac{2}{1+\cosh(\sqrt8\,\beta/\lambda)} .
\]
The direct PRE-02 comparison using \(V_w\) also gives \(d\ge\operatorname{sech}(\sqrt8\,\beta/\lambda)\). The mechanism is the classical Dobrushin strong-coupling criterion applied to the dense quadratic test at the true posterior. The domain \(14\beta<1\) does not reach the weak-bare-coupling continuum trajectory.

## 2. A precise cancellation defect for true local orbit covariance

Retain an even star of COL-24 at a given observation \(z_v\). For an even-orbit representative \(s\), put \(r=|z_v|\), \(R_s=\|s\|\), \(P_s=L_sL_s^*/R_s^2\) if \(R_s>0\), and \(h_s=\|L_s^*z_v\|=R_s\|P_s z_v\|\). \(P_s\) is an orthogonal projection onto the four-dimensional quaternionic span. Write \(P_{\parallel,s}\) for projection onto the line through \(P_s z_v\), \(P_{\perp,s}=P_s-P_{\parallel,s}\), and \(\rho=Z_4'/Z_4\). In a zero-radius star use \(P_s=0\). At \(h_s=0\) with nonzero radius, choose any line inside \(P_s\), since the axial and transverse variances are then equal. The corresponding true conditional covariance is
\[
A_s=R_s^2\big[\rho'(h_s)P_{\parallel,s}+\rho(h_s)P_{\perp,s}/h_s\big].
\]
For the actual source covariance \(c_v(z)\), insert this expression into the Ward trace minus twice the orbit covariance form. Pointwise before averaging the conditional shape, the exact defect is
\[
\begin{aligned}
\frac{3}{r^2}\|c_v\|^2-2 c_v^*A_s c_v
&=\frac{3}{r^2}\|(I-P_s)c_v\|^2\\
&\quad+\big(\tfrac{3}{r^2}-2R_s^2\rho'(h_s)\big)\|P_{\parallel,s}c_v\|^2\\
&\quad+\big(\tfrac{3}{r^2}-2R_s^2\rho(h_s)/h_s\big)\|P_{\perp,s}c_v\|^2 .
\end{aligned}
\tag{4}
\]
This identity uses the true shape law conditioned on \(z\). Neither \(c_v\) nor the observation frame is reweighted independently of that law. It supplies the signed even contribution in the previous Riccati comparison. The full-vertical Ward term adds the nonnegative \(\|T_w(V_F-V_E)\|_{\rm HS}^2\) to the even Ward term, since the two input ranges are nested.

The signs of the last two coefficients in (4) have explicit all-field control. To see it, under the tilted \(S^3\) law use the scalar \(Y=h(1-q_0)\). Its law is the \(\operatorname{Gamma}(3/2,1)\) density reweighted by \(k_h(y)=\sqrt{(1-y/(2h))_+}\). Write \(m=3/2\) for the reference mean. The bound \(1-k_h(y)\le y/(2h)\) implies \(E k_h\ge1-3/(4h)\). Since \(k_h\) is decreasing, the weighted mean of \(Y\) is at most \(m\), and hence \(\rho(h)\ge1-3/(2h)\). In particular \(2h\rho(h)\ge3\) when \(h\ge3\), so the transverse coefficient in (4) is then nonpositive by \(h\le R_s r\).

For the axial term, the reference moments give \(E[Y(Y-m)^2]=21/4\). The reweighted second moment about \(m\) is at least \(3/2-21/(8h)\) for \(h\ge3\), because the denominator is at most one and the lower bound for the numerator is positive. Cauchy–Schwarz gives
\[
|E_{k_h}Y-m|
 \le \frac{\sqrt{(21/4)(3/2)}}{2h\,E k_h}.
\]
For \(h\ge3\) the squared right-hand side is at most \(7/(2h^2)\). Thus \(h^2\rho'(h)=\operatorname{Var}_{k_h}(Y)\ge3/2-21/(8h)-7/(2h^2)\) and \([3-2h^2\rho'(h)]_+\le\min(3,9/h)\) for all \(h>0\). The bound at small \(h\) uses only nonnegative variance. Inserting these estimates into (4) and using \(h\le R_s r\),
\[
\begin{aligned}
\mathbb E\|T_wV_E\|_{\rm HS}^2-2\Delta_{\rm orb}
\le\mathbb E\sum_{v\ {\rm even}}\frac1{|z_v|^2}
\mathbb E\big[\, &3\|(I-P_s)c_v\|^2
+\min(3,9/h_s)\|P_{\parallel,s}c_v\|^2\\
&+3{\bf1}_{h_s<3}\|P_{\perp,s}c_v\|^2\ \big|\ z\big].
\end{aligned}
\tag{5}
\]
At \(h_s=0\) the axial coefficient bound means \(3\). This leaves the out-of-span response and low-field response explicit, and pays the in-span transverse term at \(h_s\ge3\) entirely. The axial factor \(3\) is asymptotically recovered as \(2h^2\rho'(h)\to3\), by dominated convergence of the first two weighted \(\operatorname{Gamma}\) moments. A posterior average of rank-four spans need not place the source vector inside the span of each shape. The signed estimate alone supplies no source-relative bound on the remaining defect. It uses the actual even orbit covariance, so does not cover the remaining odd directions in the full projection.

## 3. Actual finite Wilson obstruction to unconditional vertical cancellation

The following is a finite-volume calculation for sources in the ordinary physical Perron space, separate from (3). Put
\[
a_e(w)=\tfrac14\mathbb E[w(X)|S_e|^2]
       =\tfrac12\mathbb E[w(X)(X_e\cdot Y_e)]
\]
for a real centered physical source. Gauge-center parity and endpoint rotations give \(\mathbb E[wS]=0\) and \(\mathbb E[wSS^{\mathsf T}]=T_0=\operatorname{diag}_e(a_e I_4)\). The mixed Hessian converges in \(L^2\) to \(T_0\) along \(Z_t=\sqrt t(G+\sqrt t S)\), and \(c_t/\sqrt t\to T_0 G\) in \(L^2\) at fixed box. This follows directly by expanding the likelihood ratio \(\exp[z\cdot S-t|S|^2/2]\) at \(t=0,z=0\) in the conditional moments, using bounded \(S\), Gaussian tails and \(w\in L^2\) to dominate the remainders. In the covariance expansion the unconditional linear term vanishes and its derivative with respect to \(z\) is \(T_0\). In particular \(R(t)=t\|T_0\|_{\rm HS}^2+o(t)\) and the whole negative covariance form \(\mathbb E[c_t^* C_t c_t]\) is \(O(t)\), since \(\|C_t\|_{\mathrm{op}}\) is bounded at fixed box.

The vertical projections are scale invariant in \(z\) and continuous at each full-rank configuration. Standard Gaussian \(G\) is full rank for the full vertex gauge orbit almost surely, by the three disjoint Gaussian holonomy witnesses. On an even star with isotropic \(G_v\in\mathbb R^{24}\), each of the three normalized vertical vectors is marginally uniform on the sphere, since a unit imaginary left multiplier is orthogonal. Therefore \(\mathbb E V_E(G)=I/8\). If the finite torus is cubic, translations and axis permutations imply that \(\mathbb E\operatorname{tr}(V_F(G)_{ee})\) is the same at every link. The full rank is \(3|\Lambda|\) and the number of links is \(3|\Lambda|\), so this trace is exactly one. The \(L^2\) Hessian limit and bounded projections yield
\[
\begin{aligned}
\lim_{t\downarrow0}\mathbb E\|T_w V_E(Z_t)\|_{\rm HS}^2&=\tfrac18\|T_0\|_{\rm HS}^2,\\
\lim_{t\downarrow0}\mathbb E\|T_w V_F(Z_t)\|_{\rm HS}^2&=\tfrac14\|T_0\|_{\rm HS}^2\qquad\text{on a cubic torus}.
\end{aligned}
\tag{6}
\]
For noncubic even-sided boxes the second left-hand side is at least the first. In particular when \(T_0\ne0\), even subtracting the full covariance drift leaves a vertical contribution bounded away from zero as \(t\downarrow0\). Over \((0,\eta)\) the vertical integral is of order \(\eta\) while the drift integral is \(O(\eta^2)\). Equation (6) identifies a nonzero order of the vertical term relative to \(R(t)/t\). It is compatible with a bounded production at zero, as in (3).

To get \(T_0\ne0\) for an actual Wilson source, fix a spatial link \(e\) and let \(P_e(x)=\sum_{p\ni e}P_p(x)\), where \(P_p\) is the plaquette half trace, summed over its four incident plaquettes with the same convention as \(P_{\rm sp}\). Let \(\phi_\beta=M_\beta\psi_\beta\), here scaled so \(\int\phi_\beta=1\). It solves
\[
e^{\beta P_{\rm sp}}K_\beta\phi_\beta=\lambda_\beta\phi_\beta,\qquad
\phi_\beta=1+\beta P_{\rm sp}+O_\Lambda(\beta^2)
\tag{7}
\]
in the uniform norm at fixed volume. For (7) the rank-one operator at \(\beta=0\) has the isolated eigenvalue \(1\). More explicitly the derivative in \((\phi,\lambda)\) of the eigenvector equation together with the integral normalization maps \((k,l)\) to \((\int k-k-l,\int k)\), an invertible bounded map. Analytic implicit differentiation gives the expansion, since \(\int x\cdot y\,dy=0\) and \(\int P_{\rm sp}=0\). The nearby solution is strictly positive and is the Perron branch. Gauge invariance follows from uniqueness.

Write \(K_{\boldsymbol\gamma}\) for the electric kernel with independently variable \(\gamma_f\) in \(\exp(\sum_f\gamma_f x_f\cdot y_f)\). Then
\[
g_e(x):=\mathbb E[X_e\cdot Y_e\mid X=x]=
\left.\partial_{\gamma_e}\log(K_{\boldsymbol\gamma}\phi_\beta)(x)\right|_{\gamma_f=\beta}.
\]
The derivative holds the Perron weight \(\phi_\beta\) fixed. Among monomials in the electric expansion of total degree at most four, gauge centers force the odd-exponent support to have even degree at each vertex. Every even-exponent support at these orders is a forest and its marginal under the gauge-invariant \(\phi_\beta(y)dy\) agrees with product Haar. It thus contributes only \(x\)-independent terms. The other survivors are the ordered monomials with one factor on each edge of a simple cycle of length four. The coefficient of such a monomial from the constant part of (7) is zero. The linear term in (7) gives
\[
\int \prod_{f\in C}(x_f\cdot y_f) P_p(y)\,dy
 =4^{-4} P_p(x)\quad\text{if the edge sets of \(p,C\) coincide},
\]
and zero otherwise, by integrating each edge using \(E[y_f y_f^{\mathsf T}]=I_4/4\). This is unaffected by conjugation of reversed edges. Winding four-cycles receive no such term. The entire electric expansion is even in the common sign change \(\boldsymbol\gamma\mapsto-\boldsymbol\gamma\) because the even-sublattice gauge center flips every \(y_f\). Thus all terms of total degree five vanish. Higher terms after differentiating are \(O_\Lambda(\beta^5)\) at \(\gamma=\beta\). Dividing by the denominator, whose nonconstant part starts at order \(\beta^5\), gives
\[
g_e(x)=\text{constant in }x+\frac{\beta^4}{4^4}P_e(x)+O_\Lambda(\beta^5)
\tag{8}
\]
uniformly in \(x\). The four plaquette half traces in \(P_e\) are pairwise Haar-orthogonal and each has Haar variance \(1/4\). Thus \(P_e\) has Haar variance one. Under the physical stationary law \(\pi_\beta\), take \(w_\beta\) to be its centered unit normalization. Its standard deviation tends to one by (7) and the corresponding uniform convergence of \(\psi_\beta\). Equation (8) proves
\[
\mathbb E[w_\beta(X)(X_e\cdot Y_e)]
     = \beta^4/4^4+O_\Lambda(\beta^5)\ne 0
\]
for positive sufficiently small \(\beta\) at this fixed volume. This source proves the obstruction in (6) inside the actual ordinary Wilson formulation. The argument gives no spatially uniform remainder in (8), and makes no claim that \(w_\beta\) lies in a continuum low-energy band.

## 4. Full-gauge compensation on a fixed shape at high observation precision

The following fixed-shape limit identifies which part of the **full** Ward term can be paid by its own orbit covariance. Fix a finite torus, a deterministic quaternion signal \(s\) for which \(D_s\) has full column rank, and write \(F=F_s=D_s^*D_s\), \(V_s=D_s F^{-1}D_s^*\). Let \(A^{\rm orbit}_s(z)\) be the covariance of \(g s\) under the conditional Haar orbit law proportional to \(e^{z\cdot g s}\,dg\), where \(g\) ranges over the full vertex gauge group. This is the correct Gaussian posterior at that fixed shape because \(|g s|\) is constant. The matrix \(A^{\rm orbit}_s(z)\) is a single conditional covariance, distinct from its average over the true posterior of shapes.

For an exactly aligned observation \(z=t s\) and a real fixed \(c\perp {\rm ran}\,D_s\), one has
\[
\lim_{t\to\infty} 2t^2 c^{\mathsf T} A^{\rm orbit}_s(t s)c
=\|V_sD_c F^{-1/2}\|_{\rm HS}^2 .
\tag{9}
\]
At such an observation the exact Ward identity on a Hessian gives \(t^2\|V_sT V_s\|_{\rm HS}^2=\|V_sD_c F^{-1/2}\|_{\rm HS}^2\). Thus (9) pays precisely the vertical-output portion of the vertical-input Ward term at its leading scale. The remainder of that input term is \(t^{-2}\|(I-V_s)D_c F^{-1/2}\|_{\rm HS}^2\).

Here is a stability statement at the actual scale of Gaussian noise, conditional on this one fixed shape. Take \(z_t=t s+\sqrt t\,b_t\) with \(b_t\) in a fixed bounded set, \(|c_t|\le1\), and \(D_{z_t}^*c_t=0\). Then
\[
 \liminf_{t\to\infty}\left(
 2t^2 c_t^{\mathsf T} A^{\rm orbit}_s(z_t)c_t
 -\|V_{z_t}D_{c_t}F_{z_t/t}^{-1/2}\|_{\rm HS}^2
 \right)\ge0 .
\tag{10}
\]
The lower bound is uniform over these choices of \(b_t,c_t\) at the fixed \(s\). This formulation allows the source vector to depend on the same observation.

For the proof, let \(A_\xi\) be the real skew infinitesimal gauge action with \(A_\xi s=D_s\xi\). The stabilizer of \(s\) is finite because its Lie algebra kernel is zero. Since \(|g s|=|s|\), the maximum of \(s\cdot g s\) occurs exactly at the stabilizer, and in any chart \(g=\exp(\xi)k\) around a stabilizer element \(k\),
\[
|g s-s|^2=\xi^{\mathsf T}F\xi+O_s(|\xi|^3)
\]
with a strictly positive quadratic form. Away from these charts \(s\cdot g s\) has a strictly smaller maximum. The Haar density in each such chart is smooth and positive at zero. After writing \(u=\sqrt t\,\xi\), the density relative to Lebesgue measure is asymptotically proportional to
\[
e^{-u^{\mathsf T}Fu/2+b^{\mathsf T} D_su}
\quad\text{along any sequence with }b_t\to b.
\]
Convergence of all fixed moments follows by domination. In a sufficiently small fixed chart the negative part is bounded above by \(-\kappa_s |u|^2\) for some \(\kappa_s>0\) and the bounded-noise perturbation grows at most linearly in \(|u|\). The compact chart complement has exponentially small probability even after polynomial scaling. The limiting law is \(N(m,F^{-1})\) with \(m=F^{-1}D_s^*b\).

Along a subsequence with \(c_t\to c\), the Ward condition gives \(D_s^*c_t=-t^{-1/2}D_{b_t}^*c_t\) and \(D_s^*c=0\). In the same charts, the rescaled centered orbit observable before subtracting its posterior mean has expansion
\[
t\,c_t^{\mathsf T}(g s-s)
=-(D_{b_t}^*c_t)^{\mathsf T}u-\tfrac12 u^{\mathsf T}D_s^*D_{c_t}\,u
  +O_s(t^{-1/2}|u|^3).
\]
At the limit, \(B=D_s^*D_c\) is symmetric. The skew part of its quadratic coefficient has matrix elements \(\langle[A_\xi,A_\eta]s,c\rangle\), which vanish because the commutator is again an infinitesimal gauge action and \(c\) is horizontal. The variance under \(u=m+v\), \(v\sim N(0,F^{-1})\), is exactly
\[
(D_b^*c+B m)^{\mathsf T}F^{-1}(D_b^*c+B m)
+\tfrac12\|F^{-1/2}BF^{-1/2}\|_{\rm HS}^2 .
\]
The cross covariance is zero by oddness, and the last norm is \(\|V_sD_c F^{-1/2}\|_{\rm HS}^2\) since \(D_sF^{-1/2}\) is an isometry. This proves (9) for \(b=0\). For (10) the other variance contribution is nonnegative, and the compared Ward expression converges because \(F_{z_t/t}\to F_s>0\). Compactness of the bounded sets of \(b_t,c_t\) proves the uniform \(\liminf\) claim by taking convergent subsequences.

The constants in this fixed-shape argument need not be uniform as \(F_s\) approaches singularity or the spatial torus grows. In particular (10) does not guarantee a useful limit with \(t=\beta(a)\) along a growing sequence of boxes. Replacing a posterior average over different shapes by this one conditional covariance would also require a quantitative estimate of the actual shape posterior and its source weighting. The identity describes an exact geometric cancellation channel and its complementary output, independently of the strong-coupling closure and the low-precision obstruction above.

## 5. Reproduction

Run **python3 check.py** to regenerate **CHECKS.json**. It enumerates the weighted spatial and temporal incidence counts on three boxes, verifies the dense quadratic resampling identity and its bound on a rational toy model, tests the four-edge Haar contraction including reversed edges, and checks both the tilted-sphere scalar coefficient accounting and the shifted Gaussian Wick variance. The exact posterior, Perron limit, high-temperature estimate, and full-orbit limit are analytic. The finite checks use no sampled Wilson configurations.
