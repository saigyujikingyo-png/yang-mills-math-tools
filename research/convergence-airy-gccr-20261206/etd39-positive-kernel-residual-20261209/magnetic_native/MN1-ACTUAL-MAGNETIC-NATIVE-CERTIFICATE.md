# MN1 — A native section certifies the complete magnetically interacting SU(2) square

**Status: PROVED-DRAFT, with EXACT-FINITE-CERTIFICATE outputs on the stated fixed graph.** This is a continuous Haar Wilson control containing a genuine spatial magnetic plaquette. It is not the original four-dimensional torus, has no noncontractible electric sectors, and supplies no refinement-uniform physical-time estimate. Every class-function mode of this graph is covered; no representation cutoff defines the operator.

## 1. Actual law and complete physical operator

Take one filled square: four spatial links, four vertices, one spatial face. All four temporal Wilson couplings and the spatial magnetic coupling equal \(\beta>0\). Exact bivalent Gauss integration identifies its complete physical space with class functions of the loop holonomy \(U\in SU(2)\). Probability Haar gives the radial measure \((2/\pi)\sin^2\theta\,d\theta\), \(0\leq\theta\leq\pi\). Its orthonormal basis is

\[
\chi_n(\theta)=\frac{\sin((n+1)\theta)}{\sin\theta}=U_n(\cos\theta),\qquad n\geq0.
\]

With the temporal convolution normalized to probability, put

\[
c_n=\frac{I_{n+1}(\beta)}{I_1(\beta)},\quad a_n=c_n^4,\quad
M(\theta)=e^{\beta(\cos\theta-1)/2},\qquad A=M K_\beta^4 M.
\tag{MN1.1}
\]

The power four records the four original temporal links; it is not a fitted effective coupling. The common magnetic scalar shift does not change eigenvalue ratios. The original noncommuting magnetic factors remain. Exact graph reduction is inherited from ETD37/ETD38 SC5 and counts zero here.

The physical kernel is

\[
A(x,y)=M(x)M(y)\sum_{n\geq0}a_n\chi_n(x)\chi_n(y).
\tag{MN1.2}
\]

Here an argument of a character may denote \(x=\cos\theta\). Absolute uniform convergence follows from the coefficient majorant below. Positivity improving of the underlying Wilson convolution and positive multiplication implies a simple positive physical Perron root \(\lambda_0\). All eigenvalues are nonnegative. We seek \(q=\lambda_1/\lambda_0\) on this entire physical space.

## 2. A true positive finite-rank residual, with the endpoint factors canceled exactly

Fix any \(x\in[-1,1]\). Define

\[
H(x)=\sum_{n\geq0}a_n\chi_n(x)^2,\quad
v_x(y)=M(y)\sum_{n\geq0}a_n\chi_n(x)\chi_n(y),\quad
F_x=\frac{|v_x\rangle\langle v_x|}{H(x)}.
\tag{MN1.3}
\]

This is exactly \(A(\cdot,x)A(x,\cdot)/A(x,x)\): both endpoint factors \(M(x)\) cancel, including when they are very small. It is not the empirical covariance of a normalized column.

For a direct complete-space proof, let \(S:\ell^2\to L^2_{\rm class}\) have columns \(S e_n=\sqrt{a_n}M\chi_n\) and let \(w_x=(\sqrt{a_n}\chi_n(x))_{n\geq0}\). Then \(A=SS^*\), \(H=\|w_x\|^2\), and \(v_x=Sw_x\). Consequently

\[
F_x=S\frac{|w_x\rangle\langle w_x|}{\|w_x\|^2}S^*,\qquad
E_x=A-F_x\geq0.
\tag{MN1.4}
\]

The general native-projection mechanism is shared with the PK track; it is not counted again as an MN event. The new return below evaluates its actual magnetic integrals and complete residual, rather than replacing them with a nonmagnetic rotor or a finite representation model.

Let

\[
J(x)=\|v_x\|^2,\qquad T=\operatorname{Tr} A,\qquad
\mu(x)=J(x)/H(x),\qquad \tau(x)=T-\mu(x)=\operatorname{Tr}E_x.
\]

Min–max and positivity give, without an unknown vacuum vector,

\[
\boxed{\quad\lambda_0(A)\geq\mu(x),\qquad
\lambda_1(A)\leq\tau(x),\qquad q\leq\frac{\tau(x)}{\mu(x)}.\quad}
\tag{MN1.5}
\]

Indeed \(\|E_x\|\leq\operatorname{Tr}E_x\), and every vector perpendicular to \(v_x\) has \(F_x\)-quadratic form zero. This covers any rare or high representation physical state.

## 3. Exact magnetic integration by positive fusion

Write \(z_\beta=e^{-\beta}2I_1(\beta)/\beta\). Elementary integration of the character against the Haar radial density gives

\[
b_l:=\int M^2\chi_l\,dU
=e^{-\beta}\frac{2(l+1)}{\beta}I_{l+1}(\beta)
=z_\beta(l+1)c_l>0.
\tag{MN1.6}
\]

For completeness, \(\sin\theta\sin((l+1)\theta)\) is half the difference of \(\cos(l\theta)\) and \(\cos((l+2)\theta)\). The integral representation of \(I_l\), followed by its integration-by-parts recurrence, yields (MN1.6). Equivalently it follows by integrating the positive exponential series. No approximation of \(e^{\beta\cos\theta}\) is made.

The finite geometric-series identity for \(\chi_n\chi_m\) yields

\[
B_{nm}:=\int M^2\chi_n\chi_m\,dU
=\sum_{l=|n-m|,\;\mathrm{step}\;2}^{n+m}b_l.
\tag{MN1.7}
\]

Thus all \(B_{nm}>0\), and \(0<B_{nn}\leq1\) since \(M^2\leq1\) and \(\|\chi_n\|_2=1\). The finite magnetic entries do not require multidimensional quadrature:

\[
T=\sum_{n\geq0}a_n B_{nn},\qquad
J(x)=\sum_{n,m\geq0}a_na_m\chi_n(x)\chi_m(x)B_{nm}.
\tag{MN1.8}
\]

Characters at the chosen nodes may have either sign. Those signs are retained in the full double sum; positivity of \(B\) does not permit dropping cancellations in \(J\).

## 4. Every omitted representation is paid

Termwise comparison in the positive Bessel series proves

\[
0<c_n\leq\frac{(\beta/2)^n}{(n+1)!}.
\tag{MN1.9}
\]

In fact the ratio of the \(k\)-th summands of \(I_{n+1}\) and \(I_1\) is \((\beta/2)^n(k+1)!/(k+n+1)!\leq(\beta/2)^n/(n+1)!\). This bound is inherited from the ETD36 interval engine.

For a finite evaluation core \(n\leq K\), define

\[
\mathcal T_{p,d}(K)=\sum_{n>K}(n+1)^d c_n^p.
\]

The successive ratios of its factorial majorant equal

\[
\frac{(\beta/2)^p}{(n+2)^{p-d}(n+1)^d},
\]

which decrease for \(p\geq d\geq0\). Once the first ratio is below one, the first omitted majorant divided by one minus that ratio bounds the entire infinite tail. The program uses \((p,d)=(4,0),(4,2),(8,2)\).

Let \(H_K,J_K,T_K\) be the sums over the core and let \(g_K=\sum_{n\leq K}a_n\chi_n(x)\chi_n\). Then

\[
0\leq T-T_K\leq\mathcal T_{4,0},\qquad
0\leq H-H_K\leq\mathcal T_{4,2},
\]

\[
\|g-g_K\|_2^2\leq\mathcal T_{8,2},\qquad
|J-J_K|\leq2\|g_K\|_2\sqrt{\mathcal T_{8,2}}+\mathcal T_{8,2}.
\tag{MN1.10}
\]

The last assertion follows from \(J=\|Mg\|^2\), \(\|M\|\leq1\) and Cauchy–Schwarz. This controls the actual magnetic cross terms, including every core–tail return. It is stronger than declaring a truncated matrix sufficiently large.

## 5. Strict replay and outcomes

`native_su2_intervals.py` imports the unchanged ETD36 rational interval engine. It encloses every \(I_n(\beta)\) by a finite positive series and a geometric remainder, and similarly encloses \(e^\beta\); the reciprocal bounds \(e^{-\beta}\). Every arithmetic operation rounds outward to a 90-decimal rational grid. All nodes have rational \(\cos\theta\), so the recurrence \(U_{n+1}(x)=2xU_n(x)-U_{n-1}(x)\) is exact. Floating conversion is used only to display already-certified interval endpoints.

The run uses \(K=\max(32,2\beta+24)\). It produced 548 Bessel intervals from 25,437 positive-series terms, 588 exponential-series terms, and 28,836 magnetic fusion entries. All twelve complete-space certificates have valid outward enclosures; ten prove \(q<1\), while two correctly reject the proposed node as insufficient.

| \(\beta\) | Identity node \(x=1\) | Thermal node \(x=1-1/\beta\) | Fixed bulk node \(x=1/2\) |
|---:|---:|---:|---:|
| 1 | 0.010592330 | 0.003725754 | 0.003841057 |
| 4 | 0.096125864 | 0.042608003 | 0.072579044 |
| 16 | 0.079811040 | 0.032804086 | 3.051055236 — fails |
| 64 | 0.077000620 | 0.031173260 | 19006.711463 — fails |

Displayed successful bounds are rounded upward; the JSON retains the full endpoints. A failed native-node certificate does not imply a gapless model. The strong difference between fixed bulk and thermal nodes triggers MN2's original-Wilson localization analysis.

### One noncommuting second-moment replay for the root PM2 mechanism

At \(\beta=4\), \(x=3/4\), the program also certifies the root PM2 power-residual formula on this actual magnetic model. Set

\[
G_3=\langle v_x,A v_x\rangle
=\sum_l a_l\left(\sum_n B_{ln}a_n\chi_n(x)\right)^2,
\qquad \operatorname{Tr}A^2=\sum_{n,m}a_na_m B_{nm}^2.
\]

Then

\[
\operatorname{Tr}E_x^2
=\operatorname{Tr}A^2-2G_3/H+\mu^2,
\qquad q\leq\frac{\sqrt{\operatorname{Tr}E_x^2}}{\mu}.
\tag{MN1.11}
\]

All noncommuting magnetic factors remain in \(B\). For a rigorous evaluation core, write \(A=A_K+R\) with \(R\geq0\), \(\operatorname{Tr}R\leq t=\mathcal T_{4,0}\), \(\|A_K\|\leq1\), and \(\|R\|\leq t\). Therefore

\[
0\leq\operatorname{Tr}A^2-\operatorname{Tr}A_K^2\leq2t+t^2.
\]

With \(h_2=\|g_K\|^2\) and \(\delta^2=\mathcal T_{8,2}\), the column and operator tails give

\[
|G_3-\langle v_K,A_Kv_K\rangle|
\leq 2\sqrt{h_2}\,\delta+\delta^2+t h_2.
\]

Here \(\|A\|\leq1\) controls the two column errors. Thus the entire infinite spectrum is paid before forming (MN1.11). The strict interval result is

\[
\boxed{q\leq0.040480173},
\]

which improves this node's trace-residual bound \(0.042608003\). This single replay is a check of PM2, not a third MN event. No additional Bessel or fusion inputs are required.

## 6. Source and event scope

The MN1 trigger was recorded at **2026-12-09 01:19:54 UTC** before lookup. SciSpace discovered kernel/Cholesky literature; no abstract was treated as a proof. The original author-hosted paper by A. Townsend and L. N. Trefethen, *Continuous analogues of matrix factorizations*, Proc. R. Soc. A 471 (2015), 20140585, DOI 10.1098/rspa.2014.0585, was retrieved in full: https://people.maths.ox.ac.uk/trefethen/analogues.pdf . Sections 8–9, printed pp.15–19, including the complete proofs of Theorems 8.1 and 9.1, were read. Its continuous rank-one elimination and preservation of positive residuals supply the mechanism; its unverified floating Chebfun implementation is not used as evidence. Its analyticity/exponential convergence theorem is not claimed to provide a uniform lattice constant here.

The same native-projection theorem is not counted twice with the PK track. MN1's substantive return is the original magnetically interacting Wilson integration, explicit all-representation tail budget, and executed exact finite certificate. The special-function arithmetic, inherited graph reduction, source refresh, code execution and internal review are not additional ETD events.

**Still open:** a growing four-dimensional physical graph, its actual integrated native sections, all torus electric sectors, fixed positive physical time, and a refinement-uniform residual/spectral margin.
