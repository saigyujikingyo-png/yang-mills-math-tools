# MN3 — Original Wilson native columns require small gauge-invariant curvature cost

**PROVED-DRAFT.** This return concerns the actual **isotropic four-dimensional Wilson transfer at one time step**, on a fixed untwisted periodic three-dimensional spatial slice, with continuous SU(2) variables, exact Gauss projection and all eight electric sectors. It is not a refinement-uniform physical-time estimate. The dependence on the number of original links and faces is explicit.

## 1. The new obstacle: raw proximity to identity is physically wrong

MN2 concerns a single filled cycle. A naive extension measuring every original link's distance from the identity fails on the torus: an arbitrary pure gauge configuration can be far from the identity in raw coordinates while every plaquette is flat. Nontrivial flat torons also have zero magnetic action but need not be gauge equivalent to the identity. Those fields cannot be discarded by a supposed magnetic penalty.

Let \(\mathcal X=SU(2)^E\) be the complete spatial link space, \(P\) the number of spatial faces, and \(\mathcal G=SU(2)^V\) the local gauge group. Spatial periods are at least four, so each face contains four distinct links and each spatial link lies in four faces. On a cubic torus, \(E=P=3V\). Define the actual magnetic defect

\[
D(U)=\sum_p(1-\operatorname{Re}U_p),\qquad M(U)=e^{-\beta D(U)/2}.
\tag{MN3.1}
\]

Probability Haar is used on every factor. Write \(K=\bigotimes_eK_\beta\), let \(\mathsf G\) be exact gauge averaging, and put

\[
H=\mathsf G K=K\mathsf G,\qquad A=MHM.
\tag{MN3.2}
\]

This is the full original physical transfer after common temporal and magnetic scalar normalization. No plaquette is deleted, no source law is replaced and no gauge is pinned.

## 2. Exact gauge averaging and the quotient chord distance

For unit quaternion links, define

\[
d(U,V)^2=\sum_e(1-\operatorname{Re}(U_eV_e^{-1}))
=\tfrac12\sum_e\|U_e-V_e\|_{\mathbb R^4}^2,
\]

\[
\delta_{\mathcal G}(U,V)=\min_{g\in\mathcal G}d(U,g\cdot V).
\tag{MN3.3}
\]

The minimum exists by compactness. Gauge transformations act orthogonally on each quaternion link, so \(d\) is a gauge-invariant metric under simultaneous transformations and \(\delta_{\mathcal G}\) is the metric of the orbit quotient. It vanishes precisely for gauge-equivalent configurations. There is no measurable gauge-choice assumption.

The actual temporal Wilson kernel is exactly

\[
K(U,V)=z_\beta^{-E}e^{-\beta d(U,V)^2},\qquad
H(U,V)=\int_{\mathcal G}K(U,g\cdot V)\,dg.
\]

Therefore

\[
0<H(U,V)\leq z_\beta^{-E}e^{-\beta\delta_{\mathcal G}(U,V)^2}.
\tag{MN3.4}
\]

This inequality bounds the entire positive Haar integral by its largest integrand. **It does not replace that integral by an exponential of an average orbit distance.** The latter would have the wrong Jensen direction; an average distance between two copies of the same orbit can even be positive. This distinction prevents a new version of gauge-coordinate locking.

The complete kinetic operator has a nonnegative spectrum and fixes the constant function. Since gauge averaging commutes with it, \(H\geq|1\rangle\langle1|\). The difference has a continuous operator-positive kernel and therefore a nonnegative diagonal; no pointwise nonnegativity of its off-diagonal entries is asserted. Thus

\[
H(U,U)\geq1.
\tag{MN3.5}
\]

## 3. Curvature cost is Lipschitz on the quotient

Quaternion multiplication and inversion preserve Euclidean differences. Telescoping the product around a spatial face gives

\[
\|U_p-V_p\|\leq\sum_{e\in\partial p}\|U_e-V_e\|.
\]

Since \(\sqrt{1-\operatorname{Re}U_p}=\|U_p-1\|/\sqrt2\), the reverse triangle inequality, the four-link face length, and the four-face link incidence imply

\[
\begin{aligned}
|\sqrt{D(U)}-\sqrt{D(V)}|
&\leq\frac1{\sqrt2}\left[\sum_p\left(\sum_{e\in\partial p}\|U_e-V_e\|\right)^2\right]^{1/2}\\
&\leq\left[8\sum_e\|U_e-V_e\|^2\right]^{1/2}=4d(U,V).
\end{aligned}
\]

Apply this to \(U,g\cdot V\), use gauge invariance of \(D\), and minimize over \(g\). We obtain

\[
\boxed{|\sqrt{D(U)}-\sqrt{D(V)}|\leq4\delta_{\mathcal G}(U,V).}
\tag{MN3.6}
\]

The constant does not count sites; the growing volume enters elsewhere. Weighted Cauchy–Schwarz now gives the decisive original-action relation

\[
D(U)\leq\big(\sqrt{D(V)}+4\delta_{\mathcal G}(U,V)\big)^2
\leq9\big(D(V)+2\delta_{\mathcal G}(U,V)^2\big).
\tag{MN3.7}
\]

This uses the Wilson chord action directly, improving the less natural geodesic conversion constant \(1+2\pi^2\) to **9**.

## 4. Full physical native approximation with complete electric center orbits

Choose a fixed finite list \(U_1,\ldots,U_r\) representing distinct gauge orbits. Include every image under the spatial center group \(\mathbb Z_2^3\) when a center-commuting approximation is wanted, then merge gauge-equivalent duplicates exactly. Such merging does not change the retained physical column span. Electric center flips preserve every spatial plaquette and hence \(D\).

Cancel the endpoint factors \(M(U_i)\) exactly, and define

\[
T_{ij}=H(U_i,U_j),\quad v_i(V)=M(V)H(V,U_i),\quad
J_{ij}=\langle v_i,v_j\rangle,\quad F=VT^{-1}V^*.
\tag{MN3.8}
\]

Once \(T\) is invertible, the exact positive feature projection gives \(0\leq F\leq A\). All columns are physical; a complete center orbit makes \(F\) commute with every electric center transformation. The residual controls every neutral and charged source, rather than one selected sector.

Set \(D_*=\min_iD(U_i)>0\) and \(\delta_*=\min_{i\ne j}\delta_{\mathcal G}(U_i,U_j)>0\) for \(r>1\). By (MN3.4)–(MN3.5),

\[
\lambda_{\min}(T)\geq1-(r-1)z_\beta^{-E}e^{-\beta\delta_*^2}.
\tag{MN3.9}
\]

For \(r=1\), use \(T\geq1\). At every fixed finite graph and fixed distinct node list, (MN3.9) is at least \(1/2\) for all sufficiently large \(\beta\). The threshold is explicitly paid below.

From the actual positive kernel bound and (MN3.7),

\[
\begin{aligned}
J_{ii}
&=\int e^{-\beta D(V)}H(V,U_i)^2\,dV\\
&\leq z_\beta^{-2E}\int
e^{-\beta[D(V)+2\delta_{\mathcal G}(V,U_i)^2]}\,dV
\leq z_\beta^{-2E}e^{-\beta D(U_i)/9}.
\end{aligned}
\tag{MN3.10}
\]

Under \(T\geq I/2\), the whole retained positive operator obeys

\[
\boxed{\quad \|F\|\leq\operatorname{Tr}F
\leq2r c_0^{-2E}\beta^{3E}e^{-\beta D_*/9}.\quad}
\tag{MN3.11}
\]

Here \(c_0\) is the rigorous one-link normalization constant from MN2. The native columns are not sampled independently; no such assumption is needed.

## 5. Original physical Perron lower bound with its volume price

The constant function is a unit physical vector. Since \(M\) is gauge invariant and \(\mathsf G\) is an orthogonal projection commuting with \(K\),

\[
\lambda_0(A)\geq\langle1,A1\rangle
=\langle M,K M\rangle.
\tag{MN3.12}
\]

This removes \(\mathsf G\) only inside this exact gauge-invariant quadratic form, not from the physical kernel or from other sources.

Restrict every link of \(U\) to \(\theta(U_e)\leq\beta^{-1/2}\), and every relative temporal increment \(W_e\), where \(V_e=U_eW_e\), to the same cap. With \(c_b=8/(3\pi^3)\) and \(C_0\) from MN2, the first restriction has product Haar mass at least \(c_b^E\beta^{-3E/2}\). Each temporal increment has actual Wilson probability at least \(c_b e^{-1/2}/C_0\). The restricted links obey

\[
D(U)\leq8P/\beta,\qquad D(V)\leq32P/\beta,
\]

because a face product has distance at most the sum of its four link distances. Thus \(M(U)M(V)\geq e^{-20P}\). No magnetic interaction is removed: it is bounded below on this actual integration region. This proves

\[
\boxed{\quad\lambda_0(A)\geq
d_{E,P}\beta^{-3E/2},\qquad
d_{E,P}=e^{-20P}\left(\frac{c_b^2e^{-1/2}}{C_0}\right)^E>0.
\quad}
\tag{MN3.13}
\]

Combining (MN3.11)–(MN3.13),

\[
\frac{\operatorname{Tr}F}{\lambda_0(A)}
\leq2r\exp\left[-\frac{\beta D_*}{9}
+\frac{9E}{2}\log\beta+20P+C_* E\right],
\tag{MN3.14}
\]

where the universal constant is

\[
C_*=2\log(c_0^{-1})+\log\left(\frac{C_0}{c_b^2e^{-1/2}}\right).
\]

The constant \(C_*\) is independent of \(E,P,\beta\). For a fixed graph and fixed finite nonflat node list, the right-hand side tends to zero. Consequently

\[
\frac{\|A-F\|}{\lambda_0(A)}\to1.
\tag{MN3.15}
\]

No large residual-moment order repairs those missing physical directions at this one time step.

## 6. Exact thresholds and limitations

For \(r>1\), a sufficient finite threshold for the Gram condition is

\[
\beta\delta_*^2\geq
\log(2(r-1))+E\log(c_0^{-1})+\frac{3E}{2}\log\beta.
\tag{MN3.16}
\]

For the retained trace to vanish relatively along any proposed sequence, (MN3.16) must hold and

\[
\frac{\beta D_*}{9}-\frac{9E}{2}\log\beta-20P-C_*E-\log(2r)\to+\infty.
\tag{MN3.17}
\]

These conditions expose why the fixed-graph result cannot be silently exported to refinement, where \(E,P\) grow. In particular they do not assert that actual thermal nodes satisfy a positive \(D_*\) of the required scale. Haar-rough arbitrary configurations and complete configurations sampled from the actual thermal diagonal law have different laws; this argument never substitutes one for the other.

Pure gauges satisfy \(D=0\) and \(\delta_{\mathcal G}\) zero to their original orbit, so the theorem does not falsely suppress them. Flat torons likewise have \(D=0\), even when gauge inequivalent. They remain valid possible physical directions. The construction includes all center images but proves no uniform contraction in their sectors.

Most importantly, (MN3.15) concerns **\(A\)**. It does **not** establish failure for the physical block \(A^N\) when \(N\) grows with refinement. Repeated propagation can align rare endpoint columns with the true Perron vector. The same limitation applies to MN2. A theorem at fixed graph and one time step cannot be used as a no-go at fixed positive physical time.

## 7. Original proof read and event scope

The new gauge/flat-moduli obstruction was recorded at **2026-12-09 01:30:43 UTC** before lookup. Read Y. Mroueh, S. Voinea and T. Poggio, *Learning with Group Invariant Features: A Kernel Perspective*, original MIT-hosted December 2015 manuscript, https://cbmm.mit.edu/sites/default/files/publications/LearningInvarianceKernel_NIPS2015.pdf . Section 1.1, the invariant feature construction, and the complete proof of Theorem 1 in Appendix A, printed pp.9–11, were read. The extracted mechanism is exact Haar orbit averaging of positive features. Its mean orbit-distance formula is explicitly **not** used as the quotient metric or as a bound on the Wilson exponential. No learning/sample-complexity assertion or Gaussian random-template surrogate is imported.

The same-gate return is the original Wilson Gauss-quotient chord bound, curvature cost \(D/9\), original physical Perron lower bound, full center-orbit retention and explicit volume thresholds above. The general native projection, old raw-gauge-lock warning, source lookup, arithmetic checks and review are inherited or zero-credit items. The new result remains PROVED-DRAFT; it supplies an honest failure criterion, not the missing four-dimensional nonperturbative contraction.
