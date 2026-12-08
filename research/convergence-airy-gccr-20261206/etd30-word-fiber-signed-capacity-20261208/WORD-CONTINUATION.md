# ETD30-W4/W5 — Actual signed source matrices and the concentrating-source obstruction

2026-12-08. Baseline supplied by the coordinator:
e3581554d0722292821d91de3c0fea03be494dde.

**Status: PROVED-DRAFT. Two additional genuine ETD events.** This
continuation follows W3's actual word-fiber gate. It does not replace the
actual Wilson law, establish the required source family, or identify word
capacity with a physical transfer gap.

The first result replaces a full output-density comparison by a finite
matrix of actual signed moments. A continuous SU(2) example has exact
capacity \(3/(4\sqrt{10})\) on the complete constant-plus-fundamental
source space, although its unrestricted capacity is one. The second
result shows why every fixed finite source test can pass while the full
source bound fails: an explicit polynomial family concentrates on the
remaining exceptional output region, with a quantitative logarithmic rate.

## 1. W4 trigger and new source mechanism

**Failed estimate.** W3's sufficient uniform bound on the paired word-fiber
likelihood ratio is too strong for a prescribed finite source family.
For the smooth bounded input \(a_1(P)=\chi_2(P)^2\), W2 proves that the
unrestricted output capacity is one. A pointwise output comparison cannot
give any useful strict constant, even if the requested physical probes
only involve a small collection of low representation coefficients.

**New primary mechanism read before the return.** Lasserre's
arXiv:1009.0125v3, Theorem 3.2 and its proof, represents integration
against a signed measure through quadratic moment matrices; Theorem 4.1
and §4.1 turn the resulting bound into a generalized eigenvalue problem.
The dual sum-of-squares interpretation in arXiv:1011.0138, §3.3, was also
read. The return below uses this mechanism on the actual joint sign and
source law, not an independently sampled surrogate.

## 2. W4a — A finite actual signed projection theorem

Let \(\nu\) be a finite positive common measure on
\((s,Y)\in\{-1,+1\}\times\mathcal Y\). It may already contain every Wilson
interaction, twist weight, retained exterior variable and normalization
factor. The variable \(Y\) must contain every observable used by the
source. It need not consist only of the output word.

Choose measurable source amplitudes
\(\phi=(\phi_1,\ldots,\phi_d)^{\mathsf T}\) with finite quadratic moments.
Define Hermitian matrices

\[
B_{ij}=\int\overline{\phi_i(Y)}\phi_j(Y)\,d\nu,\qquad
A_{ij}=\int s\,\overline{\phi_i(Y)}\phi_j(Y)\,d\nu.
\tag{C1}
\]

For \(f_c(Y)=\sum_jc_j\phi_j(Y)\), the common nonnegative source is
\(F_c=|f_c|^2\). Its class bias is exactly

\[
b_c=\frac{c^*Ac}{c^*Bc},\qquad c^*Bc>0.
\tag{C2}
\]

Consequently the following statements are equivalent:

\[
|b_c|\leq q\quad\hbox{for every }c,
\qquad
-qB\preceq A\preceq qB.
\tag{C3}
\]

They also control every finite sum of the sources \(|f_c|^2\).
There is no separate rare-class denominator. The same positive common
measure defines both matrices.

**Proof and null directions.** Positivity gives \(B\geq0\) and
\(-B\preceq A\preceq B\). If \(c\in\ker B\), then \(f_c=0\)
\(\nu\)-almost everywhere, so \(Ac=0\) as well. Thus the problem descends
to the finite-dimensional range of \(B\), where its exact constant is

\[
q_{\phi}=
\left\|B^{-1/2}AB^{-1/2}\right\|_{\operatorname{ran}B}.
\tag{C4}
\]

The Rayleigh quotient and the Hermitian variational principle prove
(C2)–(C4); alternatively (C3) is the definition of the two positive
quadratic forms \(qB\pm A\). This formulation permits a direct
positive-semidefinite certificate without numerical inversion.
\(\square\)

This is a projection of the **actual sign**, not a replacement of that
sign by a retained detector. All signed cancellation in the entries of
\(A\) is kept. The source Gram matrix \(B\) here is distinct from the
local staple Gram matrices in ETD27.

### C1b. Actual moment errors can be sufficient even when density ratios are uncontrolled

Suppose reference matrices satisfy
\(-q_0B_0\preceq A_0\preceq q_0B_0\). If the actual matrices satisfy

\[
B\succeq(1-\delta_B)B_0,\qquad
-\delta_A B_0\preceq A-A_0\preceq\delta_A B_0,\qquad \delta_B<1,
\tag{C5}
\]

then on the admitted source space

\[
q_\phi\leq
\min\!\left\{1,\frac{q_0+\delta_A}{1-\delta_B}\right\}.
\tag{C6}
\]

Indeed, \(A\preceq(q_0+\delta_A)B_0\preceq
(q_0+\delta_A)B/(1-\delta_B)\), and the negative inequality is identical.
No pointwise comparison of the underlying input weights is used.
Every entry in (C5), however, must be computed or bounded under its
stated common law; correct unweighted marginal moments do not suffice.

For a differentiable actual Gibbs family
\(d\nu_\lambda=e^{\lambda V}d\nu_0/Z_\lambda\), its moment derivatives are

\[
\partial_\lambda A_{ij}
=\operatorname{Cov}_{\nu_\lambda}
 (s\,\overline{\phi_i}\phi_j,V),\qquad
\partial_\lambda B_{ij}
=\operatorname{Cov}_{\nu_\lambda}
 (\overline{\phi_i}\phi_j,V),
\tag{C7}
\]

under the usual finite-integrability/differentiation assumptions.
Thus (C5) admits an actual signed-response route using finitely many
observables. Equation (C7) is an exact interface, not a bound on these
covariances in four-dimensional Wilson theory.

### C1c. Positive subkernels require a source-sensitive matrix occupation bound

Let \(\nu=\nu_{\rm good}+\nu_{\rm bad}\), both nonnegative, and suppose
the good source matrices obey
\(-q_0B_{\rm good}\preceq A_{\rm good}\preceq q_0B_{\rm good}\).
If

\[
B_{\rm bad}\preceq \delta B,
\tag{C8}
\]

then

\[
q_\phi\leq q_0+(1-q_0)\delta.
\tag{C9}
\]

The proof uses \(-B_{\rm bad}\preceq A_{\rm bad}\preceq
B_{\rm bad}\) and adds the two unnormalized forms. This is W3's positive
subkernel idea made uniform over a source space. Ordinary probability
mass of the bad event is insufficient unless the source concentration is
also controlled.

For a probability measure and invertible \(B\), define
\(\ell(Y)=\phi(Y)^{\mathsf T}B^{-1}\overline{\phi(Y)}\).
The rank-one inequality
\(\overline{\phi}\phi^{\mathsf T}\preceq\ell B\) implies

\[
B_{\rm bad}\preceq
\left(\int_{\rm bad}\ell\,d\nu\right)B.
\tag{C10}
\]

This gives an explicit occupation price for the chosen source space.
If the observables are real, the transpose/conjugation distinction
disappears. The proof is Cauchy–Schwarz after whitening by \(B^{1/2}\).

## 3. W4b — Exact complete fundamental-source contraction for a non-Haar SU(2) word

Use W2's positive word law on the continuous group \(SU(2)\),

\[
p_\epsilon(U)=r^+(U)+\epsilon r^-(U),\qquad
r=\mathcal L(-X^2Y^2Z^2),\qquad -1/3\leq\epsilon\leq1.
\tag{C11}
\]

It is realized by \(w=[P,Q][P,R]\), with
\(P\) of density \(1+\epsilon\chi_3(P)\) and independent Haar \(Q,R\).
The actual two-sector common law is

\[
d\nu(s,U)=\tfrac12p_\epsilon(sU)\,dU,\qquad s=\pm1.
\tag{C12}
\]

Write \(U=c+\mathbf v\), as a unit quaternion. Take the complete source
amplitude space

\[
\mathcal V_{\rm fund}
=\operatorname{span}_{\mathbb C}\{1,c,v_1,v_2,v_3\}.
\tag{C13}
\]

This includes all matrix coefficients of the fundamental representation,
not only its character. Rotational invariance, \(\chi_3=4c^2-1\), and
the complete moments of \(r\) give

\[
B=\operatorname{diag}\!\left(1,\frac5{18},
                   \frac{13}{54},\frac{13}{54},\frac{13}{54}\right),
\qquad
A_{01}=A_{10}=\frac{\epsilon}{8},
\tag{C14}
\]

with all other entries of \(A\) zero. Here index zero denotes the
constant. For example
\(\mathbb E_{r^+}c^2=(1+1/9)/4=5/18\),
\(\mathbb E_{r^+}v_i^2=(1-5/18)/3\), and
\(\int c\,r^-\,dU=\frac12\int\chi_2r\,dU=1/8\).

It follows that

\[
\boxed{\quad
q_{\rm fund}(\epsilon)=\frac{3|\epsilon|}{4\sqrt{10}}
\quad}
\tag{C15}
\]

for every source \(F=|a+b_0c+\mathbf b\cdot\mathbf v|^2\) and every
finite sum of such squares. The maximizing eigenspace already lies in
\(\operatorname{span}\{1,c\}\); adding directional fundamental sources
does not worsen the constant for this central joint law.

For an exact rational certificate, take \(q=1/4\) and
\(|\epsilon|\leq1\). The nontrivial block of \(qB\pm A\) has determinant

\[
\frac{5}{288}-\frac{\epsilon^2}{64}
\geq\frac1{576}>0.
\tag{C16}
\]

The remaining diagonal entries are positive. Thus \(q_{\rm fund}<1/4\)
is certified without a floating eigenvalue argument. If an actual
comparison has the moment errors
\(\delta_A\leq1/8,\ \delta_B\leq1/4\) relative to these reference
matrices, (C6) gives the concrete sufficient bound \(q_\phi\leq1/2\).
Proving those two actual moment inequalities is an unpaid physical task.

The function in (C10) for this source basis is

\[
\ell(U)=1+\frac{18}{5}c^2+\frac{54}{13}(1-c^2)
\leq\frac{67}{13}.
\tag{C17}
\]

Consequently an actual bad event of pooled mass \(e\) costs at most
\((67/13)e\) in the source-matrix sense (C8) for this particular law.
This finite-dimensional bound explains how very small high-capacity
regions can be harmless to the displayed source space.

At \(\epsilon=1\), the unrestricted capacity remains one by W2, while
(C15) is approximately \(0.23717\). This is an explicit separation,
for a positive law on \(SU(2)\), between full likelihood-ratio control and the
actual signed response of a prescribed complete low-representation
source family.

### Abelian control at exactly the same source resolution

For \(U(1)\), every commutator is one, under arbitrary input weights.
The corrected output under the two sectors is therefore \(U=s\).
On \(\operatorname{span}\{1,\operatorname{Re}U\}\),

\[
B=I_2,\qquad A=\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad q_\phi=1.
\tag{C18}
\]

The source \(F(U)=|1+\operatorname{Re}U|^2\) detects the sign exactly.
Strictly positive approximations to this source have biases tending to
one. Thus (C15) reflects a non-Abelian word mechanism at the specified
source resolution. It does not yet distinguish the complete physical
spectra of the two theories.

## 4. W5 trigger — Every fixed finite source block can pass while the full bound fails

**New failed inference.** After obtaining (C15), one might enlarge the
source space through finite representation cutoffs and infer a full
source-uniform contraction from strict contraction at each cutoff.
This changes the order of quantifiers. W2's density has a logarithmic
spike at \(I\), so the constants may approach one as the source degree
increases.

**New primary mechanism read before this return.** De Klerk–Laurent,
arXiv:1703.00744v1, Theorem 4.1 and its proof via Lemmas 4.4–4.5,
construct normalized positive polynomial densities approximating
concentrated Boltzmann densities. The degree/temperature relation makes
source concentration explicit. We do not import the paper's convex-body
rate into the SU(2) weighted measure. Instead, the following construction
has an exact beta law; Euler's beta integral and the digamma asymptotic
were checked in DLMF 5.12.1 and 5.11.2.

## 5. W5a — An explicit polynomial source has bias tending to one

Set \(\epsilon=1\), so the word law is \(r\), and define

\[
f_N(U)=\left(\frac{1+\operatorname{Re}U}{2}\right)^N,\qquad
F_N=|f_N|^2,\qquad N\geq1.
\tag{C19}
\]

These are ordinary polynomial sources; \(f_N\) belongs to the span of
\(\chi_1,\ldots,\chi_{N+1}\). They are bounded by one before source
normalization. Their class bias is

\[
b_N=
\frac{\int F_N(U)[r(U)-r(-U)]\,dU}
     {\int F_N(U)[r(U)+r(-U)]\,dU}.
\tag{C20}
\]

**Theorem W5.**

\[
\boxed{\quad
1-b_N=
\frac{4\log2}
{\log N+\gamma+3\log2+O((\log N)/N)}
,\qquad N\longrightarrow\infty.
\quad}
\tag{C21}
\]

Here \(\gamma\) is Euler's constant. The rate is for this explicit
source sequence; no optimal asymptotic for all degree-\(N\) sources is
claimed.

**Proof.** Put \(c=\cos\theta\) and
\(y=(1-c)/2=\sin^2(\theta/2)\). Haar measure pushed to \(y\) has density

\[
\frac8\pi\,y^{1/2}(1-y)^{1/2}\,dy.
\]

After multiplying by \(F_N=(1-y)^{2N}\) and normalizing, one obtains
exactly

\[
Y_N\sim\operatorname{Beta}(3/2,2N+3/2).
\tag{C22}
\]

Let \(\pi_N\) denote this Haar-source probability measure, before the
additional word density \(r\). Set
\[
R_N=\mathbb E_{\pi_N}r(\theta),\qquad
\widetilde R_N=\mathbb E_{\pi_N}r(\pi-\theta).
\]

W2 gives the endpoint expansions
\[
r(\theta)=1-\log\theta+O(\theta^2|\log\theta|),\qquad
r(\pi-\theta)=\log2+O(\theta^2).
\tag{C23}
\]

Differentiate Euler's beta integral to obtain
\[
\mathbb E\log Y_N=\psi(3/2)-\psi(2N+3),\qquad
\mathbb E Y_N=\frac{3}{4N+6}.
\tag{C24}
\]

Also \(\mathbb E[Y_N|\log Y_N|]=O((\log N)/N)\), either by another
beta differentiation or by the same formula at shape \(5/2\).
For \(y\leq1/2\),
\(\theta=2\arcsin\sqrt y\) implies
\(\log\theta=\log2+\tfrac12\log y+O(y)\).
The complementary beta tail is exponentially small, including its
integrable logarithmic endpoint factor. Thus all errors in (C23) have
the displayed expectations, and
\[
R_N=
1-\log2-\tfrac12\psi(3/2)+\tfrac12\psi(2N+3)
+O((\log N)/N)
=\tfrac12(\log N+\gamma+\log2)
+O((\log N)/N),
\tag{C25}
\]
where \(\psi(3/2)=2-\gamma-2\log2\). Similarly,
\[
\widetilde R_N=\log2+O(1/N).
\tag{C26}
\]

Since \(1-b_N=2\widetilde R_N/(R_N+\widetilde R_N)\), (C21) follows;
absorbing the numerator's \(O(1/N)\) into the denominator changes its
remainder by only \(O((\log N)/N)\). \(\square\)

### Exact finite arithmetic for the concentrating sequence

There is no need to approximate a Fourier tail when computing a fixed
\(b_N\). Expand

\[
(2+\chi_2)^{2N}=\sum_d a_{N,d}\chi_d.
\tag{C27}
\]

All coefficients are nonnegative integers, obtained recursively from
\(\chi_2\chi_d=\chi_{d-1}+\chi_{d+1}\), with \(\chi_0=0\).
The common factor \(4^{-2N}\) in \(F_N\) cancels, giving

\[
b_N=
\frac{\sum_d a_{N,d}[1-(-1)^{d-1}]/d^2}
     {\sum_d a_{N,d}[1+(-1)^{d-1}]/d^2}.
\tag{C28}
\]

In particular \(b_1=9/46\), \(b_2=625/2252\).
The checker evaluates these finite rational sums and compares them with
independent continuous integration. Formula (C21) is proved analytically,
not inferred from the finite list.

## 6. W5b — The exact quantifier obstruction survives strictly positive internal weights

Let \(\mathcal V_D=\operatorname{span}\{\chi_1,\ldots,\chi_D\}\).
For the actual pooled word law \(r^+dU\), its two matrices are explicitly

\[
B^{(D)}_{jk}=
\sum_{\substack{d=|j-k|+1,\,|j-k|+3,\ldots,j+k-1\\d\ {\rm odd}}}
\frac1{d^2},\qquad
A^{(D)}_{jk}=
\sum_{\substack{d=|j-k|+1,\,|j-k|+3,\ldots,j+k-1\\d\ {\rm even}}}
\frac1{d^2}.
\tag{C29}
\]

Write \(q_D\) for their generalized absolute spectral radius.
Every fixed finite \(D\) has \(q_D<1\): both \(r(U)\) and \(r(-U)\) are
strictly positive for \(0<\theta<\pi\), so each nonzero source in this
space has strict bias less than one; compactness of the \(B\)-unit
sphere makes the maximum strict. Positivity on the interior follows
also from the Clausen formula: it increases initially, then decreases
to zero only at \(\pi\).

The spaces are nested, so \(q_D\) is nondecreasing. The sources (C19)
and (C21) imply

\[
q_D\uparrow1.
\tag{C30}
\]

For \(p_\epsilon\), \(B^{(D)}\) is unchanged and \(A^{(D)}\) is
multiplied by \(\epsilon\); hence the exact finite-space capacity is
\(|\epsilon|q_D\).

Now introduce an abstract refinement parameter \(a\in(0,1)\), and put
\(\epsilon(a)=1-a\). Every internal weight
\(1+(1-a)\chi_3(P)\) is smooth and strictly positive. For every fixed
\(D\),

\[
\sup_{0<a<1}q_D(a)\leq q_D<1,
\qquad\hbox{but}\qquad
\sup_D q_D(a)=1-a\longrightarrow1.
\tag{C31}
\]

This is a continuous SU(2) counterexample to the implication
\[
(\forall D)(\exists q_D<1)\ \hbox{uniform in }a
\quad\Longrightarrow\quad
(\exists q<1)(\forall D)\ \hbox{uniform in }a.
\]
The abstract parameter is not asserted to be a Wilson lattice spacing.
The example isolates the precise source-coverage and uniformity failure.
Unlike the U(1) control (C18), its first source block contracts strongly.
Consequently passing a non-Abelian low-source control still does not
establish a complete physical gap.

## 7. Repair conditions for the actual joint source law

### Retain exterior information inside the matrix, or condition the matrix on it

If a retained exterior variable is \(z\), sources may have amplitudes
\(f(z,U)=\sum_j c_j(z)\phi_j(U)\). To admit arbitrary measurable
coefficient fields \(c(z)\), it is sufficient to prove
\[
-qB(z)\preceq A(z)\preceq qB(z)
\quad\hbox{almost everywhere in the actual exterior law}.
\tag{C32}
\]
Integrating the conditional quadratic forms proves the source bound.
The condition is also necessary for this unrestricted coefficient-field
class: a countable dense set of coefficient vectors and indicators of
exterior sets detect any violation.

An inequality only for the averaged matrices controls constant
coefficients, not \(z\)-adaptive sources. Alternatively include the
required exterior functions directly in the finite basis of (C1).
Root's A3 directional counterexample remains a regression test; it is
not counted again here.

### Pay an actual source-tail budget before completing a dense family

Let \(\mu\) be the actual pooled law of all retained source variables,
and let \(\sigma(Y)=\mathbb E[s\mid Y]\). Multiplication by \(\sigma\)
is a self-adjoint contraction on \(L^2(\mu)\). Suppose a finite source
space \(\mathcal V\) has compressed capacity \(q_0\), and decompose a
unit-norm source amplitude orthogonally as \(f=g+h\), with
\(g\in\mathcal V\), \(\|h\|=t\). Then

\[
|\mathbb E[s|f|^2]|
\leq q_0(1-t^2)+2t\sqrt{1-t^2}+t^2.
\tag{C33}
\]

This is the finite-space estimate for \(g\), followed by the contraction
bound on the cross term and on \(h\). In particular a uniform
\(t\leq\delta\) gives the convenient sufficient bound
\[
|b_f|\leq\min\{1,q_0+2\delta+\delta^2\}.
\tag{C34}
\]

The tail must be small in the actual pooled \(L^2\) norm, with the full
exterior/source dependence retained. A Haar coefficient cutoff does not
automatically give this estimate after Wilson reweighting.
For (C19), normalized amplitudes converge weakly to zero in
\(L^2(r^+dU)\); their mass concentrates near the Haar-null point \(I\).
Thus their distance from every fixed finite source space tends to one,
so this repair condition correctly rejects the counterexample.

To prove the weak convergence, split a bounded test function into a
small neighborhood of \(I\) and its complement. On the neighborhood use
Cauchy–Schwarz and its arbitrarily small \(r^+dU\) mass. On the
complement \(f_N\) decays exponentially, while its norm decays only
polynomially with a logarithmic factor by (C22)–(C25). Extend from
bounded tests to \(L^2\) by density.

The physical next gate is therefore a uniform actual matrix inequality
plus a proved source-tail/coverage estimate, or an independently
established all-source fiber/subkernel theorem. No choice of a fixed
number of low character probes can discharge that gate by itself.

## 8. New primary reads and evidence scope

1. J. B. Lasserre, A new look at nonnegativity on closed sets and
   polynomial optimization, arXiv:1009.0125v3 (12 May 2011).
   <https://arxiv.org/pdf/1009.0125>.
   Read Theorem 3.2 and proof, Theorem 4.1 and proof, §4.1's quadratic
   moment/generalized eigenvalue interpretation. Adapted finite
   signed-moment mechanism; no imported Wilson conclusion.
2. J. B. Lasserre, Bounding the support of a measure from its marginal
   moments, arXiv:1011.0138v1 (31 October 2010).
   <https://arxiv.org/pdf/1011.0138>.
   Read moment/localizing definitions, §3.3 and the displayed
   sum-of-squares dual derivation. This supports the source-family
   interpretation, not a claim that a finite moment list determines
   the actual full law.
3. E. de Klerk and M. Laurent, Comparison of Lasserre's measure-based
   bounds for polynomial optimization to bounds obtained by simulated
   annealing, arXiv:1703.00744v1 (2 March 2017).
   <https://arxiv.org/pdf/1703.00744>.
   Read Theorem 4.1 and its proof via Lemmas 4.4–4.5, including positive
   polynomial approximation and normalization. Its geometric and rate
   hypotheses are not silently transferred to SU(2); (C21) is derived
   directly here.
4. NIST DLMF 5.12.1 and 5.11.2:
   <https://dlmf.nist.gov/5.12.E1>,
   <https://dlmf.nist.gov/5.11.E2>.
   Read Euler's beta integral and the positive-real digamma asymptotic.
   The differentiated beta moments and endpoint error budget are
   explicitly supplied above.

SciSpace discovery records:
<https://scispace.com/papers/a-new-look-at-nonnegativity-on-closed-sets-and-polynomial-vre4h14gj5>;
<https://scispace.com/papers/comparison-of-lasserre-s-measure-based-bounds-for-polynomial-2i6h8bgbrc>.

The three public laboratory method cards and the community U(1)
adversarial source were already refreshed in this same ETD30 task as
recorded in WORD-LEDGER.md. They are reused for these two continuation
events; no additional laboratory proof read or external model execution
is claimed.

The separate checker uses exact rational character recurrences and
finite matrix minors, followed by continuous quadrature and numerical
eigenvalue diagnostics. It performs no interacting Wilson Gibbs
sampling, no Lean verification and no continuum extrapolation.
