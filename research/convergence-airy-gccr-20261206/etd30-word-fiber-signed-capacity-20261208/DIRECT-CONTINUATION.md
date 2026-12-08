# ETD30 DS4–DS5 — certified matrix propagation and invisible slow modes

Date: 2026-12-08. Continues the three completed mathematical returns in
DIRECT-SIGNED.md. These are two further obstacle-driven returns, not a
recount of the preceding proofs or their verification. Statements are
**PROVED-DRAFT** at the stated finite/operator scope. Application to the
original isotropic Wilson law and the physical full-spectrum problem
remains **OPEN**.

The actual-law contract in DIRECT-SIGNED.md §1 applies throughout. All
Hilbert norms and source Gram matrices use true marginal probability
laws. A candidate channel below is a countermodel for an abstract
inference, not an assertion about a sampled four-dimensional Wilson field.

## 1. DS4 trigger: single-step norms can erase actual matrix cancellation

The bound in DIRECT-SIGNED.md (4.3) avoids the absolute value of the
integral kernel, but its product of scalar compressed norms can still
lose the cancellation within a sequence of finite matrices.

For example, with \(0<\alpha<1\), on two projective states with uniform
probability let
\[
 T=\begin{pmatrix}0&\alpha\\0&0\end{pmatrix},\qquad
 Q=\alpha\begin{pmatrix}0&1\\1&0\end{pmatrix}
       +(1-\alpha)\begin{pmatrix}1/2&1/2\\1/2&1/2\end{pmatrix}.
 \tag{1.1}
\]
This \(Q\) is strictly positive and doubly stochastic; \(|T|\le Q\), with
\(|T_{xy}/Q_{xy}|<1\) on every entry. Thus it defines a strictly positive
center-lifted pair law. Nevertheless
\[
 \|T\|=\alpha,\qquad T^2=0. \tag{1.2}
\]
In the full two-dimensional source frame, leakage is zero. A bound by
\(\prod_i\|T\|\) sees only \(\alpha^r\), which is arbitrarily close to one
at fixed \(r\) as \(\alpha\uparrow1\). Direct matrix propagation gives
exact zero already at \(r=2\). Nor would powers of \(T^*T\) reproduce this
physical composition.

A second obstruction is numerical: orthogonalizing observables in an
estimated or Haar Gram matrix does not make them orthonormal in the
actual marginal law. Small matrix errors can be enlarged by an
ill-conditioned true Gram matrix. An unverified SVD is not an upper
bound for every consistent actual matrix.

### Primary mechanism retrieved

Read Rump, *Verification methods: Rigorous results using floating-point
arithmetic*, Acta Numerica 19 (2010), §§10.3, 10.8.1 and 10.11. The
relevant mechanisms are preconditioning against original input data,
certifying positive definiteness with the full matrix residual, and
certifying a norm upper bound via \(s^2I-A^*A\succeq0\). The text
explicitly distinguishes a computed nearby singular value from a
verified bound on the largest one.

The following theorem is a new discrete deduction for the present signed
channels. It requires no Markov mixing theorem and retains the entire
small-matrix suffix products.

## 2. DS4 return: whole-matrix suffix certificate

Let \(T_i:H_i\to H_{i-1}\) be actual contractions, with consistent true
marginals as before. Let \(U_i:\mathbb C^{d_i}\to H_i\) be isometries
onto selected actual source spaces. Choose **any** finite matrices
\(\widehat A_i:\mathbb C^{d_i}\to\mathbb C^{d_{i-1}}\), and suppose
\[
 \rho_i\ge\|T_iU_i-U_{i-1}\widehat A_i\|. \tag{2.1}
\]
The chosen matrices need not themselves be contractions or normal.

**Theorem DS4.1.**
\[
 \boxed{
 \|T_1\cdots T_rU_r\|
 \le \|\widehat A_1\cdots\widehat A_r\|
 +\sum_{i=1}^r\rho_i
          \|\widehat A_{i+1}\cdots\widehat A_r\|.}
 \tag{2.2}
\]
The empty suffix has norm one.

**Proof.** Write \(E_i=T_iU_i-U_{i-1}\widehat A_i\). Substitution,
starting from the rightmost factor, gives the exact identity
\[
 T_1\cdots T_rU_r-U_0\widehat A_1\cdots\widehat A_r
 =\sum_{i=1}^r T_1\cdots T_{i-1}E_i
                       \widehat A_{i+1}\cdots\widehat A_r. \tag{2.3}
\]
The unprojected actual prefixes contract, while \(U_0\) is an isometry.
Take operator norms without replacing a small-matrix suffix by a product
of its individual norms. \(\square\)

If \(A_i=U_{i-1}^*T_iU_i\),
\(\epsilon_i\ge\|(I-U_{i-1}U_{i-1}^*)T_iU_i\|\), and
\(e_i\ge\|A_i-\widehat A_i\|\), then the two residual components have
orthogonal output spaces. Therefore
\[
 \|T_iU_i-U_{i-1}\widehat A_i\|
       \le\sqrt{\epsilon_i^2+e_i^2},\qquad
 \text{one may take }\rho_i=\sqrt{\epsilon_i^2+e_i^2}. \tag{2.4}
\]
In particular, no independence between the compression error and the
leakage is being asserted.

This is useful even when all \(\|A_i\|\) are close to one. It also
identifies the remaining risk: an erroneous small suffix can contaminate
the conclusion unless the one-step defects in (2.1) are paid and the
norms of the finite products are upper bounds, not just approximations.

## 3. Nonorthogonal true Gram data with explicit uncertainty

Choose linearly independent observables via a synthesis map
\(F_i:\mathbb C^{d_i}\to H_i\). Their true data are
\[
 G_i=F_i^*F_i,\qquad
 M_i=F_{i-1}^*T_iF_i,\qquad
 C_i=F_i^*T_i^*T_iF_i. \tag{3.1}
\]
Use any invertible numerical preconditioner \(W_i\), fixed once chosen,
and write
\[
 H_i=W_i^*G_iW_i,\quad
 \widetilde M_i=W_{i-1}^*M_iW_i,\quad
 \widetilde C_i=W_i^*C_iW_i. \tag{3.2}
\]
Assume rigorous data bounds supply
\[
\begin{split}
 &\|H_i-I\|\le\delta_i<1,\\
 &\|\widetilde M_i-\widehat A_i\|\le u_i,\qquad
 \|\widetilde C_i-\widehat C_i\|\le v_i,
\end{split} \tag{3.3}
\]
with \(\widehat C_i\) Hermitian. Nothing requires \(W_i\) to be the
exact inverse square root of an estimated Gram matrix. The first bound
proves \(G_i\) positive definite a posteriori.

The actual isometry is
\[
 U_i=F_iW_iH_i^{-1/2}. \tag{3.4}
\]
Set \(b_i=(1-\delta_i)^{-1/2}\). Functional calculus gives
\(\|H_i^{-1/2}\|\le b_i\) and
\(\|H_i^{-1/2}-I\|\le b_i-1\). Hence the exact compressed matrix
\[
 A_i=H_{i-1}^{-1/2}\widetilde M_iH_i^{-1/2}
\]
satisfies
\[
 \boxed{e_i:=(b_{i-1}b_i-1)\|\widehat A_i\|
                +b_{i-1}b_i u_i
       \ \ge\ \|A_i-\widehat A_i\|.} \tag{3.5}
\]
Indeed, split the difference into changes in the two inverse square
roots and the middle data error. The coefficient
\((b_{i-1}-1)b_i+(b_i-1)=b_{i-1}b_i-1\).

Likewise, the true input-frame squared-image Gram
\(C_i^{\rm orth}=U_i^*T_i^*T_iU_i\) satisfies
\[
 c_i:=(b_i^2-1)\|\widehat C_i\|+b_i^2v_i
       \ \ge\ \|C_i^{\rm orth}-\widehat C_i\|. \tag{3.6}
\]
Let
\[
 \widehat D_i=\widehat C_i-\widehat A_i^*\widehat A_i,\qquad
 d_i=c_i+2\|\widehat A_i\|e_i+e_i^2.
 \tag{3.7}
\]
Since the true leakage Gram is
\(D_i=C_i^{\rm orth}-A_i^*A_i\succeq0\),
\[
 \|D_i-\widehat D_i\|\le d_i,\qquad
 \boxed{\|(I-U_{i-1}U_{i-1}^*)T_iU_i\|^2
       \le \lambda_{\max}(\widehat D_i)+d_i.} \tag{3.8}
\]
Any rigorously valid upper bound for the last right side can be used.
It must be nonnegative whenever the input bounds are consistent with an
actual contraction. The nominal \(\widehat D_i\) need not be positive.
Choose \(\epsilon_i\) as an upper square root of this quantity.

Use (3.5)--(3.8) in (2.4) and then (2.2). Every uncertainty source is
explicit: marginal Gram, signed cross moment, squared-image Gram, and
finite matrix multiplication/norm evaluation. Conditioning of the
source coordinates is paid through \(\delta_i\), rather than hidden in
an approximate orthogonalization.

### 3.1 A genuinely verifiable finite certificate

For Hermitian interval/rational input, one can bound a matrix error by
its Frobenius norm or by a certified bound on
\(\sqrt{\|E^*E\|_\infty}\). For Hermitian \(D\),
\[
 \lambda_{\max}(D)\le
       \max_j\left(D_{jj}+\sum_{k\ne j}|D_{jk}|\right). \tag{3.9}
\]
Alternatively prove \(s^2I-A^*A\succeq0\) by a verified Cholesky residual,
as in Rump's mechanism. These are finite matrix **certification** steps;
they do not require taking the rowwise absolute value of the full
Wilson integral kernel.

The companion continuation script includes an exact rational example.
It uses the strictly positive lifted law (1.1), true nonorthogonal
source observables, a rational preconditioner, and nonzero rational
uncertainty allowances in (3.3). All square-root upper bounds are rounded
**up** by an integer-arithmetic test. The full suffix certificate is
strictly below the scalar product-of-norms bound. This is a certificate
for that stated finite law and input enclosure. Other numerical
experiments remain ordinary floating-point diagnostics.

The actual isotropic task is to supply such enclosures of (3.1) under
the common Wilson conditional law. A noisy estimate without a rigorous
error model does not supply them. Even exact finite data do not by
themselves establish the full spectrum, as the next return demonstrates.

## 4. DS5 trigger: exact finite source data can miss a large slow mode

Suppose the frame Gram, all compressed signed matrices, the full
squared-image Gram, and even every repeated-time source correlation are
known exactly. Could one infer a full odd spectral gap merely by
increasing the accuracy of those finitely many source measurements?

The obstacle is more severe than a rare slow trap: there can be a
bounded odd slow mode of full probability mass, exactly orthogonal to
every specified source. The leakage of the chosen frame can still be
zero. A low rank source family therefore needs an explicit completeness
or regularity statement.

### Primary mechanism retrieved

Read Allan Pinkus, *A Simple Proof of the Hobby--Rice Theorem*, Proc.
Amer. Math. Soc. 60 (1976), 82--84, Theorem A and its full proof.
It constructs a sign-valued function annihilating finitely many
integrals, using an odd continuous map on the \(\ell^1\) sphere and
Borsuk's antipodality theorem. The original Hobby--Rice 1965 publisher
PDF was inaccessible through the retrieval tool; no claim to have read
that file is made. Pinkus's author-hosted proof was obtained and read.

Also inspected Lazarev--Lieb, arXiv:1205.5059v3, Theorem 1.1, Corollary
1.2 and the beginning of its proof. Its smooth **complex phase**
multiplier is not silently converted into a real positive kernel.
The smooth real group countermodel below instead has an explicit
Fourier construction.

## 5. DS5 return: a finite-data invisibility theorem

**Theorem DS5.1.** Let \(G=SU(2)\) with probability Haar measure and let
\(\mathcal F\subset L^2(G)\) be any finite-dimensional source space.
There is a measurable real function \(w\) with
\[
 w(-u)=-w(u),\quad |w(u)|=1\ \text{a.e.},\quad
 \langle w,f\rangle=0\quad\text{for all }f\in\mathcal F. \tag{5.1}
\]
For every \(0<\alpha<1\), the density
\[
 k_\alpha(u,v)=1+\alpha w(u)w(v) \tag{5.2}
\]
defines a symmetric, strictly positive, global-center-invariant pair
law with **exactly Haar** marginals. Its conditional operator is
\[
 P_\alpha=\Pi_{\rm const}+\alpha\,|w\rangle\langle w|. \tag{5.3}
\]
For every \(f\in\mathcal F\) and every \(n\ge1\),
\[
 P_\alpha^nf=\Pi_{\rm const}f. \tag{5.4}
\]
Thus the source Gram, all finite source cross matrices, all
squared-image Grams, and every source correlation at every positive
time agree with the completely mixing law \(P_0=\Pi_{\rm const}\).
Yet
\[
 \|P_\alpha|_{\rm odd}\|=\alpha,\qquad
 \langle w,P_\alpha^nw\rangle=\alpha^n. \tag{5.5}
\]

**Proof of the annihilator.** Write
\(u=(z_1,z_2)\in\mathbb C^2\), \(|z_1|^2+|z_2|^2=1\). Haar measure has
coordinates
\[
 z_1=\sqrt t\,e^{i\psi_1},\qquad
 z_2=\sqrt{1-t}\,e^{i\psi_2},\qquad
 dt\,\frac{d\psi_1}{2\pi}\frac{d\psi_2}{2\pi},
 \quad 0<t<1.
\]
Take the fundamental center section \(0\le\psi_1<\pi\); the antipode
adds \(\pi\) to both phases. For each real and imaginary part of a
basis function \(f\), integrate \(f(u)-f(-u)\) over \(t,\psi_2\).
This gives finitely many real integrable functions of
\(\psi_1\in[0,\pi]\), because \(L^2\subset L^1\) on probability space.
Hobby--Rice supplies \(\sigma(\psi_1)\in\{-1,1\}\) orthogonal to all
those integrated functions. Define \(w=\sigma\) on the section and
\(w(-u)=-w(u)\) on its antipode. This proves (5.1).

Oddness gives \(\int w=0\); hence (5.2) has both Haar marginals and
lies between \(1-\alpha\) and \(1+\alpha\). Equation (5.3) is its
integral operator, with \(\|w\|_2=1\). Orthogonality proves (5.4),
and the odd restriction is the rank-one eigenvalue \(\alpha\).
\(\square\)

The construction can also preserve a given center-invariant marginal
absolutely continuous with respect to Haar: absorb its density into
the finite integrals used in the annihilator construction and use
(5.2) relative to that marginal's product law. This fixes the marginal;
it does **not** establish that the resulting joint density is a Wilson
band kernel.

This is a universal-inference obstruction:
**for every fixed finite source set there exists a positive continuous
group-state law hiding a slow mode from it**. It is not one fixed
operator invisible to an entire dense source family. Nor is it a
counterexample to four-dimensional Yang--Mills confinement.

## 6. Smooth finite Haar law invisible to every prescribed polynomial cutoff

The discontinuous sign in Theorem DS5.1 is unnecessary for the usual
finite polynomial/Peter--Weyl source cutoff. Let \(d\) be the maximum
total degree in the four real quaternion coordinates. Choose an odd
integer \(N>d\), and define the smooth real function
\[
 w_K(u)=\tanh\!\left(K\,\operatorname{Re}(z_1^N)\right),\qquad K>0.
 \tag{6.1}
\]
It is center-odd and \(|w_K|<1\). At fixed \(t\), its dependence on
\(\psi_1\) has period \(2\pi/N\) and changes sign under
\(\psi_1\mapsto\psi_1+\pi/N\). Consequently all its Fourier
frequencies are nonzero odd multiples of \(N\). A coordinate polynomial
of total degree at most \(d\) has \(\psi_1\) frequencies of magnitude at
most \(d\), so
\[
 \int_G w_K(u)f(u)\,du=0
 \quad\text{for every such polynomial }f. \tag{6.2}
\]
The same statement covers any finite collection of matrix elements
whose coordinate-polynomial degree is bounded by \(d\).

For \(0<t_0<1\), put
\[
 k_{K,t_0}(u,v)=1+t_0w_K(u)w_K(v). \tag{6.3}
\]
This kernel is smooth, strictly positive by \(k\ge1-t_0\), has Haar
marginals, and has the exact odd eigenvalue
\[
 \lambda_{K,t_0}=t_0\|w_K\|_2^2. \tag{6.4}
\]
Every measured low-degree source has exactly the same images and
moments as under complete mixing. The zero set of
\(\operatorname{Re}(z_1^N)\) has Haar measure zero. Dominated
convergence therefore gives \(\|w_K\|_2^2\to1\) as \(K\to\infty\),
and the hidden odd eigenvalue can approach one.

A quantitative elementary bound makes the order of choices explicit.
For \(0<\delta,\eta\le1/2\), the set
\(\{t\ge\delta,\ |\cos(N\psi_1)|\ge\eta\}\) has probability
\[
 (1-\delta)\frac{2}{\pi}\arccos\eta
 \ge(1-\delta)(1-2\eta).
 \tag{6.5}
\]
On that set,
\[
 w_K^2\ge1-4e^{-2K\delta^{N/2}\eta}. \tag{6.6}
\]
For any \(0<\varepsilon<1\), choose
\[
 \delta=\varepsilon/8,\quad \eta=\varepsilon/16,\quad
 t_0=1-\varepsilon/2,\quad
 K\ge\frac{\log(16/\varepsilon)}
               {2\delta^{N/2}\eta}. \tag{6.7}
\]
Equations (6.5)--(6.6) imply
\(\|w_K\|_2^2\ge1-\varepsilon/2\) and
\(\lambda_{K,t_0}\ge1-\varepsilon\). The positive lower kernel
bound is \(\varepsilon/2\). Derivatives are not uniformly bounded
as these parameters grow, so this construction does not refute a
separate quantitative smoothness or high-frequency estimate.

For \(U(1)\), replace (6.1) by
\(\tanh(K\cos(N\theta))\). All Fourier sources with
\(|n|<N\) remain invisible to the odd slow mode. The information
obstruction is therefore not specifically non-Abelian.

## 7. The precise source-completion requirement

For a prescribed family \(\mathcal S\) of terminal sources with norm at
most one, the finite-source theorem plus
\[
 \sup_{f\in\mathcal S}\|(I-P_N)f\|\le\tau_N \tag{7.1}
\]
gives the corresponding full-family bound
\[
 \sup_{f\in\mathcal S}\|T_1\cdots T_rf\|
 \le c_N+\tau_N, \tag{7.2}
\]
where \(c_N\) is a valid certificate such as (2.2) for the selected
source frame. No finite-rank projection satisfies \(\tau_N<1\) on
the whole infinite-dimensional unit \(L^2\) ball.

For a fixed operator on a fixed Hilbert space, nested frames with dense
union and a **uniform** certificate \(c_N\le c<1\) do imply a full
operator norm bound \(c\), by strong convergence of \(P_N\) and the
contraction property. Individual bounds \(c_N<1\) tending to one do
not. When the lattice spacing, source family, time, and frame dimension
all vary, their uniform quantifiers must be stated; a separate fixed
finite frame for each lattice cannot replace them.

One possible source-class adapter is an actual-marginal regularity
estimate. If a positive self-adjoint operator \(L\) on the **true**
\(L^2(\pi)\) has a source cutoff \(P_N\) below eigenvalue
\(\ell_{N+1}>0\), then
\[
 \|L^{s/2}f\|\le R
 \quad\Longrightarrow\quad
 \|(I-P_N)f\|\le R\ell_{N+1}^{-s/2}. \tag{7.3}
\]
This is just the spectral theorem, but its uniform Wilson/source
hypothesis is a genuine unpaid input. A Haar cutoff is not an
actual-marginal spectral cutoff unless a suitable comparison has been
proved.

Thus exact finite measurements can certify the chosen physical sources
and their explicitly controlled approximation class. They cannot
certify the entire physical spectrum without source completion,
tail/regularity control, or another argument excluding invisible
slow sectors. None of these finite constructions completes the
Wilson physical-time or continuum matching.

## 8. Primary sources and check scope

* S. M. Rump, *Verification methods: Rigorous results using floating-point
  arithmetic*, Acta Numerica 19 (2010), 287--449,
  DOI 10.1017/S096249291000005X. Read §§10.3, 10.8.1,
  10.11 including Theorem 10.2 and positive-definiteness residual
  estimates. <https://www.tuhh.de/ti3/rump/intlab/ActaNumerica2010.pdf>
* Allan Pinkus, *A Simple Proof of the Hobby--Rice Theorem*, Proc.
  Amer. Math. Soc. 60 (1976), 82--84. Read Theorem A and its full
  proof on pp. 82--83, with the original Hobby--Rice attribution.
  <https://pinkus.net.technion.ac.il/files/2021/02/hr.pdf>
* Oleg Lazarev, Elliott H. Lieb, *A smooth, complex generalization of
  the Hobby--Rice theorem*, Indiana Univ. Math. J. 62 (2013),
  1133--1141; arXiv:1205.5059v3. Read the stated theorem, real/complex
  distinction, Corollary 1.2, and proof setup. Its smooth complex
  theorem is context, not a substitute for the real positivity proof
  in §6. <https://arxiv.org/pdf/1205.5059>

Executable checks and the exact rational finite certificate are in
direct_continuation_checks.py, with the actual execution record in
direct_continuation_checks.log and direct_continuation_checks.json.

## 9. Scoped concurrent intake — zero additional ETD cycles

After DS4/DS5 execution, the coordinator reported live HEAD
0329d83a and supplied ETD30-RELATIVE-REFLECTION-SIGNED-MINCUT.md together
with the ETD29-ORBIT-STABILITY README and LATE-INTEGRATION.md.
The new R6 row-quantile argument and the stronger weak-coercivity and
whole-path reference bounds were read for compatibility. This is a
scoped intake, not another counted return or a replay of their tests.

R6 proves, under the same true marginal law, a valid bounded-source
potential estimate
\[
 \|Tf\|^2\le m-\Phi(m),\qquad
 \Phi(m)=\int_0^m\ell^\uparrow(u)\,du,\quad
 0\le\ell\le d,\quad
 d=1-\int|T^*T|,\quad m=\|f\|^2.
\]
Its row distribution condition can be stronger than a global mean-loss
condition and needs no even-gap or WPI input. It is complementary to
the direct spectral capacity and finite-matrix certificates here.

It still passes through the absolute Gram kernel:
\(\Phi(m)\le\mathbb E\ell\le\delta=\mathbb E d\).
Consequently, in the independent-column redundancy example with
\(\delta\le\exp[-Mq_\beta^{4w}/2]\), no choice of that row potential
can certify an \(M\)-uniform one-step loss at fixed \(w/\beta\).
The direct odd norm and source-frame certificate remain able to do so.
This does not invalidate the row criterion on actual laws where its
quantiles are favorable. Conversely, the present abstract direct
criterion does not prove such favorable actual Wilson spectral data.

Preserve the concurrent weak-coercivity coefficient
\(\delta/[s(2+\delta)]\), its bounded-source remainder \(\omega/s\),
and its proved composition with a \(3\zeta\) floor. No older
\(\delta/(8s)\) or \(4\zeta\) constant is reinstated by this packet.

Also preserve the sharp same-even-law whole-path reference error
\[
 \Delta(\eta)=\frac{2\eta}{1+\sqrt{1-\eta^2}},\qquad
 \eta=\max_i\eta_i,
\]
which does not grow with the number of bands. The present theorems use
the actual \(T_i\) directly and incur no weak-reference error. If they
are applied to a comparison product with the **same actual even
\(q_i\)** and the concurrent comparison hypotheses are paid, add its
whole-product \(\Delta(\eta)\) once. One must not replace it by a new
sum over bands, or change actual source marginals by an independent
reference law.
