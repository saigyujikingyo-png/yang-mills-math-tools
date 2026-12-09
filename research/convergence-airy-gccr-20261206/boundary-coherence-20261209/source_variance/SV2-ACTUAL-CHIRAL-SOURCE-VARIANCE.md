# SV2 — Quantitative actual conditional source variance on a growing chiral family

2026-12-09. **PROVED-DRAFT, subject to same-team review.** This uses the
same connected filled-cactus Wilson graphs, exact continuous integration
and true Perron law as SV1. The inherited PST20 EX3 variance identity
does not itself estimate its Wilson variance; this note supplies such a
lower bound on a specified growing, physically admitted source family.
It is not a lower bound on all physical sources of the four-dimensional
target. No independence of the final physical transition rows is assumed.

## 1. The actual replica law and the quantitative objective

Use the notation of SV1. In particular \(P_M\) is the actual physical
Doob transition, with stationary law represented by
\(\mu=\pi_\beta^{\otimes M}\), and \(P_M^N\) has density \(p_N\) with
respect to that same law. Work on the ordered pair representation with
stationary law \(\mu^{\otimes2}\). Set

\[
\begin{split}
 a_N(x,y)&=p_N(x_1,y_1)p_N(x_2,y_2),\\
 b_N(x,y)&=p_N(x_1,y_2)p_N(x_2,y_1),\\
 D_N&=(a_N+b_N)/2,\quad B_N=(a_N-b_N)/2,\quad
 R_N=(a_N-b_N)/(a_N+b_N).
\end{split}
\tag{1}
\]

The original physical kernel is used in both assignments, with the
original stationary measure. More precisely, all kernels are represented
on the same rooted-holonomy probability space with its final \(G\)
projection retained, as in SV1 (3); the gauge-null complement is never
identified with a physical source. On this common redundant
representation \(D_N\) is Markov and \(B_N\) is the
physical exterior transfer. Symmetrization and antisymmetrization commute
with product propagation, so these are exactly the powers of the
one-step operators, \(D_N=D_1^N\) and \(B_N=B_1^N\).

For a centered physical source \(f\), let

\[
 (\mathcal J_2f)(x_1,x_2)=\frac{f(x_1)-f(x_2)}{\sqrt2}.
\tag{2}
\]

Then \(\|\mathcal J_2f\|=\|f\|\) and
\(B_N\mathcal J_2f=\mathcal J_2P_M^Nf\). This admission of the genuine
source into the replica space is inherited from PST20 EX1/EX4. Define

\[
 J_N(x)=\int D_N(x,y)|R_N(x,y)|^2\,d\mu^{\otimes2}(y),
\quad
 L_N(F)=\int(1-J_N)|F|^2\,d\mu^{\otimes2}.
\tag{3}
\]

The actual conditional source variance is

\[
 \mathcal E_N(F)=\frac12\int
 D_N(x,y)D_N(x,z)
 |R_N(x,y)F(y)-R_N(x,z)F(z)|^2\,
 d\mu^{\otimes2}(x)d\mu^{\otimes2}(y)d\mu^{\otimes2}(z).
\tag{4}
\]

Here the two outgoing endpoints are independent only conditional on the
same actual row \(x\). The true EX3 identity is

\[
 \|F\|^2-\|B_NF\|^2=L_N(F)+\mathcal E_N(F).
\tag{5}
\]

The row in (3) is \(J_N\), not the different transported row \(D_NJ_N\)
in some amplitude estimates.

We estimate (4) for every source in the single, growing subspace

\[
 \mathcal V_M=\operatorname{span}\{f_I:|I|=3\},
 \qquad \dim\mathcal V_M=\binom M3,
\tag{6}
\]

where \(f_I\) are the exact, phase-sensitive physical eigenfunctions
constructed in SV1. They are not independent choices of source priors.

## 2. The actual source diagonal and its volume price

The inherited rooted Wilson Doob-density bound, with its magnetic and
Perron factors included, is

\[
 0<p_\beta^D(U,V)\leq\kappa_\beta=e^{4\beta}.
\tag{7}
\]

For the orthonormal triplet \(\Phi\) in SV1, Bessel's inequality gives

\[
 r_\beta^2|\Phi(U)|^2
 =\sum_{a=1}^3|\langle p_\beta^D(U,\cdot),\phi_a\rangle_{\pi_\beta}|^2
 \leq\int p_\beta^D(U,V)^2\,d\pi_\beta(V)
 \leq\kappa_\beta.
\tag{8}
\]

The final inequality uses that the row integrates to one. Thus no guessed
uniform eigenfunction bound is needed. The actual reproducing diagonal
of (6) is, by Cauchy–Binet,

\[
\begin{split}
 K_{\mathcal V_M}(U)
 &=\sum_{|I|=3}|f_I(U)|^2\\
 &=\frac16\det\!\left(\sum_{i=1}^M\Phi(U_i)\Phi(U_i)^T\right)\\
 &\leq\frac{M^3\kappa_\beta^3}{162r_\beta^6}.
\end{split}
\tag{9}
\]

Indeed \(\det S\leq(\operatorname{tr}S/3)^3\) for a positive
\(3\times3\) matrix, while (8) bounds its trace. Consequently, for
*every* \(f\in\mathcal V_M\),

\[
 \|\mathcal J_2f\|_\infty^2
 \leq C_{\beta,M}\|f\|^2,\qquad
 C_{\beta,M}=\frac{M^3e^{12\beta}}{81r_\beta^6}.
\tag{10}
\]

This is a source-matrix estimate, including arbitrary coherent
combinations of all \(\binom M3\) basis sources. A bound on one chosen
determinant would not justify that statement.

## 3. A scalar matching loss becomes exponentially small

Let \(\bar P_\beta\) be the restriction of the actual rooted \(P_\beta\)
to class functions, with stationary law \(\bar\pi_\beta\). Define the
stationary matching affinity of its \(N\)-step transition by

\[
\begin{split}
 t_{\beta,N}
 &=\int\sqrt{
 \bar p_N(u_1,v_1)\bar p_N(u_2,v_2)
 \bar p_N(u_1,v_2)\bar p_N(u_2,v_1)}
 \,d\bar\pi_\beta^{\otimes4}\\
 &\in(0,1).
\end{split}
\tag{11}
\]

The strict upper bound holds since the actual positive rooted class
transition is not a rank-one transition. Equality in Hellinger's
inequality would force all matching cross products, hence almost all
rows, to coincide.

After observing only the conjugacy class of each cell, the full
\(M\)-cell stationary transition is exactly the \(M\)-fold product of
these rooted class transitions. This follows directly from (2)–(3) in
SV1: conjugations fix class observations, product rooted propagation acts
separately on them, and the actual stationary representation is the
product Perron law. It is an observed-law identity, not independence of
the retained relative axes.

Hellinger affinity increases under observation, by conditional
Cauchy–Schwarz. Therefore the affinity of the two full stationary
matching laws in (1) is at most \(t_{\beta,N}^M\). Also

\[
 \int(1-J_N)\,d\mu^{\otimes2}
 =\int\frac{2a_Nb_N}{a_N+b_N}\,
             d\mu^{\otimes2}(x)d\mu^{\otimes2}(y)
 \leq\int\sqrt{a_Nb_N}
 \leq t_{\beta,N}^M.
\tag{12}
\]

Combining (10) and (12) yields the actual form inequality on the whole
space (6):

\[
 0\leq L_N(\mathcal J_2f)
 \leq C_{\beta,M}t_{\beta,N}^M\|f\|^2.
\tag{13}
\]

The pair-matching mechanism in (12) was already inherited; the new price
paid here is the full chiral source diagonal, not a constant chosen
after seeing one source.

## 4. Positive conditional source variance: a matrix lower bound

SV1 supplies the exact orthonormal diagonalization

\[
 P_Mf_I=r_\beta^3c_2(\beta)^{L(I)}f_I.
\tag{14}
\]

Every coefficient is at most \(r_\beta^3\), since \(0<c_2<1\). Thus
for every \(f\in\mathcal V_M\),

\[
 \|P_M^Nf\|^2\leq r_\beta^{6N}\|f\|^2.
\tag{15}
\]

Apply (5), (13), and the actual source admission (2):

\[
 \boxed{\quad
 \mathcal E_N(\mathcal J_2f)\geq
 \left[1-r_\beta^{6N}
       -\frac{M^3e^{12\beta}}{81r_\beta^6}t_{\beta,N}^M\right]\|f\|^2,
 \qquad f\in\mathcal V_M .
 \quad}
\tag{16}
\]

Equivalently the polarized conditional-variance matrix in the
orthonormal basis \(\{\mathcal J_2f_I\}\) has the same multiple of the
identity as a lower bound. Negative displayed brackets are simply
uninformative; the variance is always positive. For fixed \(\beta,N\)
the error in (16) tends to zero as \(M\to\infty\), while the scalar loss
in (13) tends to zero. The surviving contraction is quantitatively paid
by actual conditional source variation on a complete growing family of
relative-phase sources.

This uses an exact special-graph eigenfamily; it is not an independent
route to the already inherited full spectral gap on that graph. It does
establish a Wilson lower bound on the EX3 variance, which EX3 itself
left open.

## 5. Uniform cold control at a fixed original depth

We give a bound that does not leave \(t_{\beta,N}\) as an unknown
quantity when \(\beta\) grows. Fix an integer \(N\geq1\). Put

\[
 \rho=3-2\sqrt2,\qquad
 \gamma_N=(4-\rho^{2N})^{-3/2}-\frac18>0,
 \qquad
 t_N^*=\sqrt{1-\gamma_N^2/4}<1.
\tag{17}
\]

Then there exists \(\beta_0(N)<\infty\) such that

\[
 t_{\beta,N}\leq t_N^*
 \quad\hbox{for every }\beta\geq\beta_0(N).
\tag{18}
\]

The threshold is existential; no effective numerical value is claimed.

**Proof, including the probability-law transfer.** In the actual
exponential chart \(U=\exp(x/\sqrt\beta)\), SC5's full
Hilbert–Schmidt limit is the three-dimensional Gaussian transfer

\[
 C_\infty(x,y)=(8\pi)^{-3/2}
       \exp[-|x-y|^2/8-(|x|^2+|y|^2)/4].
\tag{19}
\]

Its normalized Doob transition is the three-dimensional
Ornstein–Uhlenbeck transition with correlation \(\rho\); its stationary
coordinate covariance is \(2^{-1/2}I_3\). The complete compact-operator
limit gives convergence of the normalized positive Perron vectors in
\(L^2(dx)\), after the same exact Haar chart isometry, and convergence
of the Perron roots. The simplicity and spectral isolation of the
limiting Perron vector justify this conclusion.

For fixed \(N\), Hilbert–Schmidt convergence also holds for the \(N\)th
powers: expand \(C_\beta^N-C_\infty^N\) as a telescoping sum, with one
Hilbert–Schmidt difference and uniformly bounded remaining factors.
The stationary joint densities in chart coordinates are exactly

\[
 w_{\beta,N}(x,y)=\lambda_\beta^{-N}
       \widehat\Omega_\beta(x)\,
       \widehat C_\beta^{\,N}(x,y)\,
       \widehat\Omega_\beta(y).
\tag{20}
\]

They converge in \(L^1(dx\,dy)\). For the changing-kernel term use
Cauchy–Schwarz between the Hilbert–Schmidt difference and the
unit-\(L^2(dx\,dy)\) product
\(\widehat\Omega_\beta\otimes\widehat\Omega_\beta\).
For the remaining term use convergence of that product in \(L^2\)
and the fixed limiting Hilbert–Schmidt kernel. Thus (20) transfers
the *actual* normalized joint law, not only eigenvalues.

Choose the bounded genuine class observable

\[
 g_\beta(U)=e^{-\sqrt2\,\beta(1-\operatorname{Re}U)}\in[0,1].
\tag{21}
\]

It converges in the chart to \(e^{-|Z|^2/2}\), where \(Z\) is the
standardized stationary three-dimensional Gaussian. Bounded convergence
under (20) gives

\[
 \operatorname{Cov}_{\pi_\beta,P_\beta^N}
      (g_\beta(U_0),g_\beta(U_N))\longrightarrow
 (4-\rho^{2N})^{-3/2}-\frac18=\gamma_N.
\tag{22}
\]

For the two class matching laws in (11), the statistic
\(g_\beta(u_1)g_\beta(v_1)\in[0,1]\) has expectation difference equal to
the covariance in (22). Therefore their total-variation distance is
at least \(\gamma_N/2\) for all sufficiently large \(\beta\). For two
probability densities \(a,b\), Cauchy–Schwarz in
\((\sqrt a-\sqrt b)(\sqrt a+\sqrt b)\) gives

\[
 \mathrm{TV}(a,b)\leq
 \sqrt{1-\left(\int\sqrt{ab}\right)^2}.
\tag{23}
\]

Equations (11), (22), (23) give (18). ∎

For sufficiently large \(\beta\), also
\(\rho/2\leq r_\beta\leq1/4\). Hence

\[
 C_{\beta,M}\leq C_0M^3e^{12\beta},
 \qquad C_0=\frac1{81(\rho/2)^6}.
\tag{24}
\]

If \(0<\varepsilon<1\) and

\[
 \boxed{\quad
 (-\log t_N^*)M\geq12\beta+3\log M+\log(C_0/\varepsilon),
 \quad}
\tag{25}
\]

then the whole source family obeys the explicit reserve

\[
 \mathcal E_N(\mathcal J_2f)\geq
      (1-4^{-6N}-\varepsilon)\|f\|^2.
\tag{26}
\]

The constant \(1/(-\log t_N^*)\) is extremely large even for \(N=1\);
the table in RESULTS.json records its size. The inequality is
quantitative but not numerically efficient. For fixed \(N\), (25)
can eventually be met with \(M=O_N(\beta+\log(1/\varepsilon))\), with
an additional harmless logarithmic threshold. There is no claim of
uniformity in \(N\).

## 6. Necessary controls and why this does not close the physical target

**Actual common law.** All faces and temporal factors of the stated
graph remain in (1)–(26). The conditional endpoints in (4), the source
norm, the Gram diagonal, and the matching observation all use the same
actual Perron law. The bridge axes are correlated and Gauss is never
replaced by independent per-cell class projections.

**Retained phases.** Pair-Gram compression would set every source in
(6) to zero, by SV1. The lower bound is available only if the actual
relative orientation phase is retained. This statement concerns the
configuration-observation projection; it does not assert a simultaneous
measurement of noncommuting electric charge projectors and configuration
Grams.

**U(1) and Gaussian controls.** The adjoint alternating source does not
exist for \(U(1)\). Nevertheless gapped \(U(1)\) local magnetic cells
also have ordinary source variation, and PST20 EX3's massive Gaussian
control already realizes the general variance mechanism. The Gaussian
determinant control has the same \(\rho^3\) source eigenvalue and Gram
erasure as the cold limit. Hence (16) identifies an actual non-Abelian
source direction, not a mechanism distinguishing confinement from
all Abelian or massive Gaussian theories.

**Full physical coverage.** SV1 treats the entire odd sector for its
norm bound. Inequality (16) treats only the explicitly specified
\(\binom M3\)-dimensional subspace of that sector. No extension from
this source diagonal to every odd radial source, the entire even
neutral sector, or periodic-lattice electric sectors is asserted.
The graph has no electric winding sectors. The inherited free-spectator
example shows why they cannot be silently appended to the conclusion.

**Fixed positive physical time.** In the target,
\(N\asymp t/a\) for fixed \(t>0\). Our \(\gamma_N\) decays as a
constant times \(\rho^{2N}\), and
\(-\log t_N^*\) decays as a constant times \(\rho^{4N}\).
Thus the number of cells demanded by this explicit matching-lock
estimate is exponentially large in \(N\), not an admissible
polynomial-size refining geometry. At large propagation depth the
matching loss need not be small; that is entirely consistent with
the inherited NR3-D depth result. One must not extrapolate (25) from
fixed \(N\) to physical time while keeping its constant fixed.

**Target geometry.** No original crossing magnetic plaquette between
different filled cells exists on this graph. Restoring the actual
cubic-target crossing faces changes the transfer and its true Perron
law, and may destroy the exact eigenfamily. That comparison and a
complete-source fixed-physical-time estimate remain open.

## 7. Primary-source return and count

The obstacle was that actual Wilson matching lock gave an amplitude
bound with no source-variance lower bound, while a one-source estimate
could not control coherent combinations of an increasing source family.
Cohen–Migliorati's projector-diagonal mechanism prompted the exact
source-diagonal calculation (8)–(10). Sason–Verdú's divergence
comparisons prompted using a bounded actual class statistic to pay
the cold matching-affinity constant; the required inequalities are
proved directly in (12), (23).

Equations (16) and (25)–(26) constitute one return, not separate events
for each intermediate inequality. The EX3 identity, the previously
known matching-lock mechanism, and the rooted cold limit each count
zero. Detailed primary-source reading scopes and limitations are in
SOURCES-AND-EVENTS.md.
