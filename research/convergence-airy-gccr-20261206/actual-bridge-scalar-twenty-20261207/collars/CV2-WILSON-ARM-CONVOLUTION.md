# CV2 — All-spin smoothing from actual conditional Wilson arms

Status: **PROVED-DRAFT**. Inherits the precise law, collar, source restriction and class scalar of CV1. This is a normalized bare-loop statement, not a bound on a twisted partition ratio.

## Failed estimate, reading, and repair

The CV2 prelookup ticket records the failure of one-link small even-density estimates at large \(\beta\). We retrieved Á. Baricz and S. Ponnusamy, *On Turán type inequalities for modified Bessel functions*, [arXiv:1010.3346v1](https://arxiv.org/pdf/1010.3346), §1, Eqs. (1)–(8), including their recurrence-based conversion of Turán positivity into ratio bounds. Only positive-order \(I_\nu\) facts are used; no \(K_\nu\) assertion or asymptotic approximation is needed below.

The repair is to convolve the actual independent conditional links **before** applying the inherited full-matrix commutator estimate.

## CV2.1 — Exact arm spectrum with noncentral centers retained

For \(d=1,2,\ldots\), let \(D_d\) be the dimension-\(d\) unitary SU(2) irrep. A central Wilson one-link density \(e^{h\operatorname{Re}U}/Z_4(h)\) has Fourier matrix
\[
 a_d(h)I_d,\qquad a_d(h)=I_d(h)/I_1(h),
 \quad a_1=1.
\]
Indeed character integration gives
\(\mathbb E\chi_d=(I_{d-1}-I_{d+1})/(I_0-I_2)=dI_d/I_1\).
For a translated factor centered at \(V_e\), its matrix is \(a_d(h_e)D_d(V_e)\). For an arm made of these independent factors and fixed interspersed retained links, its matrix is
\[
 \mathbb E[D_d(A)\mid R,m]
 =\Big(\prod_{e\in A\cap B}a_d(h_e)\Big)D_d(V_A(R,m)).
\tag{CV2-Fourier}
\]
The retained center \(V_A\) is the correctly ordered product of all centers and fixed links. No centers were set to the identity. This statement follows from independence of the full matrices; it does not follow from a product of character expectations.

Let \(f_A^{\rm ev}(U)=(f_A(U)+f_A(-U))/2\). Center-even Plancherel gives the exact complete-tail formula
\[
 \epsilon_A^2:=\|f_A^{\rm ev}-1\|_2^2
 =\sum_{\ell=1}^{\infty}(2\ell+1)^2
   \prod_{e\in A\cap B}a_{2\ell+1}(h_e)^2.
\tag{CV2-tail}
\]

## CV2.2 — A rational, uniform-in-background tail bound

Turán positivity \(I_n^2>I_{n-1}I_{n+1}\) makes \(I_{n+1}/I_n\) decrease with \(n\ge1\). Pair the ratios to obtain
\[
 a_{2\ell+1}(h)\le a_3(h)^\ell.
\]
The elementary integral representation makes \(I_3/I_2<1\): it is the mean of \(x\in(-1,1)\) under the positive density proportional to \(e^{hx}(1-x^2)^{3/2}\). Using \(I_1-I_3=4I_2/h\) therefore gives
\[
 0\le a_3(h)<\frac{h}{h+4}\le q_\beta:=\frac{3\beta}{3\beta+2}.
\]
Zero staples have all nontrivial coefficients zero. Put \(Q_A=\prod_ea_3(h_e)\le q_\beta^{n_A}\), where \(n_A\) is the actual number of fresh links on the arm. Summing the whole geometric-polynomial tail yields
\[
 \boxed{\epsilon_A^2\le F(Q_A^2),\qquad
 F(x)=\frac{x(9-2x+x^2)}{(1-x)^3},\quad Q_A\le q_\beta^{n_A}.}
\tag{CV2-bound}
\]
This bound is finite, nonasymptotic and contains every spin. The number of fresh links required for a fixed small \(\epsilon_A\) is \(O(\beta)\), since \(-\log q_\beta\sim2/(3\beta)\).

## CV2.3 — Actual conditional full-matrix commutator bound

The two arms in a CV1 cross are independent conditional on \(R,m\), although their centers are arbitrary and correlated through \(R\). Their commutator is \(C=ABA^{-1}B^{-1}\). It depends only on the center-even arm densities. Expanding each such density as \(1+r\), double Haar integration contributes \(I_d/d^2\), one-residual terms have norm at most \(\epsilon_A/d\) and \(\epsilon_B/d\), and the double-residual term has norm at most \(\epsilon_A\epsilon_B\). Consequently
\[
 \boxed{\left\|\mathbb E[D_d(C)\mid R,m]\right\|_{op}
 \le\min\{1,(1/d+\epsilon_A)(1/d+\epsilon_B)\}.}
\tag{CV2-matrix}
\]
The one-residual estimates use character orthogonality and Cauchy–Schwarz; the double term uses \(\|D_d(C)\|=1\). This is the inherited NC1 matrix lemma with genuinely realized conditional arms, rather than a new count of NC1.

For packed crosses \(C_i\) and retained transporter matrices \(G_i(R,m)\), conditional independence proves
\[
 \left\|\mathbb E D_d\big(G_0C_1G_1\cdots C_gG_g\big)\mid R,m\right\|
 \le\prod_i\min\{1,(1/d+\epsilon_{A_i})(1/d+\epsilon_{B_i})\}.
\]
The order of the full matrices and every transporter is retained. If both arm errors are at most \(11/200\), all \(d\ge2\) contract by at most \((111/200)^2\) per cross.

## Scope, controls, and next obstacle

This is valid separately at each discrete twist and under any prescribed nonnegative exterior source. It averages correctly over the true retained law CV1-scalar because the bound is pointwise in \(R,m\). It is neither a product law for the retained variables nor a claim that the NC1 heat core is present in Wilson's action.

For U(1), the two arm products can each mix but their commutator is identically one, so the commutator matrix contraction fails. This is a genuine non-Abelian distinction of this **observable**. It does not yet distinguish the class masses. At fixed physical length \(N\propto a^{-1}\) and logarithmic \(\beta(a)\), this bound is very strong; the next cycle must check whether that is merely bare perimeter decorrelation, rather than silently identify it with the global center class.

`checks.py` uses exact rational Bessel-series intervals, checks the displayed ratios at a range of large parameters, and computes integer arm-length thresholds using the rational complete-tail bound. The proof of the infinite tail is analytic; finite floating cutoffs are not used as tail certificates.
