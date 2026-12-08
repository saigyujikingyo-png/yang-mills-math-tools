# ETD30 — direct signed transfer, source frames, and spectral capacity

Date: 2026-12-08. Baseline supplied by the coordinator:
`e3581554d0722292821d91de3c0fea03be494dde`.
The alternate ETD29 center-redundancy draft at `1f7d13ed` is a scoped
reference; its branch is not integrated here.

**Status.** The statements below are finite mathematical deductions
**PROVED-DRAFT**, with executable diagnostics in `direct_signed_checks.py`.
The actual four-dimensional Wilson estimates needed to make the new
criteria small remain **OPEN**. No interacting Wilson Gibbs simulation,
Lean verification, external-model review, or physical mass-gap theorem is
claimed. The three substantive returns are recorded in `DIRECT-LEDGER.md`;
they do not complete the repository's twenty-cycle objective.

The new useful interface is a **finite source-frame compression with its
full residual measured under the true marginal laws**. It allows direct
signed cancellation, has no rowwise absolute Gram loss, and does not
silently remove modes outside the frame. Two complementary results give
bounded-source spectral-capacity control and a sharp three-moment
envelope. A positive continuous countermodel shows why independence of
the exterior caps cannot be inferred from independence of the bare columns.

## 1. Actual-law contract

Retain the geometry, source restrictions, and distinction between identities
and actual-law probability bounds in ETD29
`ETD29-ACTUAL-ROUTE-SCALE-WEAK-SOURCE.md`, §0. In particular:

* The slice is \(SU(2)^M/\{\pm1\}_{\rm global}\), not \(SO(3)^M\).
* Condition on the actual exterior \(\omega\), retained static labels, and
  prescribed projective endpoint data. Every original cap and source factor
  remains present. A source-relative identity uses only the previously
  admissible nonnegative integrable exterior source explicitly independent
  of the target label.
* Write the actual projected pair law as
  \(d\mu(x,y)=q(x,y)\,d\pi_X(x)d\pi_Y(y)\), where \(\pi_X,\pi_Y\) are its
  **own** marginals. Thus both integrals of \(q\) equal one.
* Let \(\xi(x,y)\in[-1,1]\) be the actual conditional mean of the relative
  center sign. Set
  \[
  Qf(x)=\int q(x,y)f(y)d\pi_Y(y),\qquad
  Tf(x)=\int q(x,y)\xi(x,y)f(y)d\pi_Y(y).
  \tag{1.1}
  \]
  Consequently \(|Tf|\le Q|f|\), and \(T\) contracts both \(L^2\) and
  \(L^\infty\), with the indicated true endpoint laws.

For a sequence, \(T_i:H_i\to H_{i-1}\), \(H_i=L^2(\pi_i)\), must be
composable actual conditional operators with the **same** \(\pi_i\) at a
shared slice. If a product is asserted to represent a Wilson conditional
amplitude, the relevant full-slice Markov disintegration and boundary
messages must first be established. Independently renormalizing isolated
bands does not establish that product identity.

These are conditional Hilbert-space statements. An outer expectation, when
used, is taken once with the original conditional law induced by the
chosen admissible source. The ETD11 unweighted tail estimate is neither
assumed nor reaudited in the proofs below. Auxiliary alternating Gram
steps are not declared to be physical time.

Finite matrix examples with uniform marginals use isometric Euclidean
coordinates for their \(L^2\) spaces; a Euclidean unit coordinate vector
there corresponds to the appropriately normalized indicator function.

## 2. DS1 — parity tensorization with true product caps

### 2.1 A precise source class for dimension-free contraction

Let \(G=SU(2)\), with probability Haar measure, and for each
\(j=1,\ldots,M\) let
\[
 d\mu_j(u,v)=Z_j^{-1}a_j(u)h_j(u^{-1}v)b_j(v)\,du\,dv. \tag{2.1}
\]
Assume \(a_j,b_j\ge0\) are nonzero integrable functions satisfying
\(a_j(-u)=a_j(u)\), \(b_j(-v)=b_j(v)\), and that \(h_j\) is a bounded,
strictly positive central kernel. The pair law is invariant under
\((u,v)\mapsto(-u,-v)\). Its conditional operator \(P_j\), normalized
using its true capped marginals, preserves even and odd parity. Let
\(r_j=\|P_j|_{\rm odd}\|\).

**Theorem DS1.1.** For the product pair law
\(\mu=\bigotimes_{j=1}^M\mu_j\), and simultaneous center reversal of
all \(M\) coordinates,
\[
 \boxed{\|P|_{\rm global\ odd}\|=\max_{1\le j\le M}r_j.} \tag{2.2}
\]
The endpoint test function need not factor across columns.

**Proof.** The full conditional operator is the Hilbert tensor product
\(\bigotimes_jP_j\), because both the joint law and its two true marginals
factor. Split each coordinate Hilbert space into its orthogonal even and
odd subspaces. The global odd space is the orthogonal sum of parity
patterns with an odd number of odd coordinates. Every even block has
norm one: it is a contraction and fixes the constant. A tensor block with
odd set \(S\ne\varnothing\) has norm \(\prod_{j\in S}r_j\), at most
\(\max_jr_j\). Conversely take an approximate norm-maximizing odd vector
in one column and constants in the others. This gives equality. \(\square\)

The source mechanism is maximal-correlation tensorization, whose primary
proofs appear in Peyre [P] and Anantharam et al. [A]. The latter explicitly
uses finite alphabets and true-marginal normalization. The continuous
parity statement above is proved directly, rather than inferred from a
finite-alphabet theorem without checking its hypotheses.

### 2.2 A cap-uniform Wilson-column bound

For the independent Wilson column reference, put
\[
 p_\beta(g)=e^{\beta\operatorname{Re}g}/F_0(\beta),\quad
 F_0(t)=2I_1(t)/t,\quad h_j=p_{\beta_j}^{*w_j}.
\]
The internal ETD26/29 character estimate gives
\(c_d(\beta)=I_d(\beta)/I_1(\beta)\le q_\beta^{d-1}\), where
\(q_\beta=I_2(\beta)/I_1(\beta)\). Hence, for \(x=q_\beta^w\),
\[
 \|p_\beta^{*w}-1\|_\infty
 \le \sum_{d\ge2}d^2x^{d-1}
 =\frac{1+x}{(1-x)^3}-1=:e(x). \tag{2.3}
\]
If \(e(x)<1\), the conditional center ratio of the lifted pair law obeys
\[
 \left|\frac{h(g)-h(-g)}{h(g)+h(-g)}\right|
 \le \frac{e(x)}{1-e(x)}. \tag{2.4}
\]
The even one-column cap factors cancel from this **local ratio**; their
actual even marginal law is still retained in \(Q_j\). The domination
\(|T_jf|\le [e/(1-e)]Q_j|f|\) proves the same upper bound for \(r_j\).

For example, \(x\le1/32\) gives
\[
 e\le\frac{4001}{29791},\qquad
 r_j\le\frac{4001}{25790}<\frac16. \tag{2.5}
\]
Using the inherited loose bound
\(q_\beta\le1-[2(1+\beta)]^{-1}\), it suffices that
\[
 w\ge\left\lceil2(1+\beta)\log32\right\rceil. \tag{2.6}
\]
Thus the capped product **reference** has a direct global odd contraction
at width \(O(\beta)\), uniformly in the number of columns and in these
possibly very concentrated **product even** caps. It is not necessary to
recover the exponentially small rowwise absolute Gram overlap discussed
in the alternate ETD29 draft. No transverse interaction of the actual
isotropic model has been discarded in a claim about that actual model:
the theorem here explicitly concerns a different, product law.

### 2.3 Global center-even caps can destroy the conclusion

Take a connected finite graph \(\Gamma\) on the \(M\) column labels and
strictly positive caps
\[
 a_K(X)=b_K(X)=
 \exp\!\left(K\sum_{\langle ij\rangle\in\Gamma}
                  \operatorname{Re}(x_i^{-1}x_j)\right). \tag{2.7}
\]
These are invariant under the **global** center but do not factor into
one-column even caps. Consider the genuine positive continuous law
\[
 d\mu_{\beta,K}(X,Y)\propto
 a_K(X)b_K(Y)
 \exp\!\left(\beta\sum_{j=1}^M
                  \operatorname{Re}(x_j^{-1}y_j)\right)dX\,dY. \tag{2.8}
\]
This is a finite Wilson-type rotor model; it is not asserted to be the
original four-dimensional conditional strip.

For fixed finite \(M,\beta\), as \(K\to\infty\), the probability Haar cap
measure concentrates on \(x_1=\cdots=x_M=u\). To see this, the continuous
cap exponent on the compact space has maximum \(|E(\Gamma)|\), attained
exactly on that diagonal by connectedness. Every closed set a positive
distance from the diagonal has a strictly smaller maximum, so its
normalized cap probability tends to zero. The common left-rotation
invariance identifies the remaining \(u\) law as Haar. The same holds for
\(Y\). Multiplication by the bounded, strictly positive longitudinal
weight preserves weak convergence and changes its limit to
\[
 d\mu_{\rm lim}(u,v)\propto
      e^{M\beta\operatorname{Re}(u^{-1}v)}\,du\,dv. \tag{2.9}
\]
Both first-coordinate marginals in (2.8) are exactly Haar by common
left-rotation invariance. The normalized odd functions
\(f_X(X)=2\operatorname{Re}x_1\),
\(f_Y(Y)=2\operatorname{Re}y_1\) therefore give
\[
 \liminf_{K\to\infty}\|P_{\beta,K}|_{\rm odd}\|
 \ge \lim_{K\to\infty}\langle f_X,P_{\beta,K}f_Y\rangle
 =\frac{I_2(M\beta)}{I_1(M\beta)}. \tag{2.10}
\]
At fixed \(\beta>0\), this tends to one with \(M\). Thus no contraction
uniform in all globally center-even correlated caps and in \(M\) follows
from the independent-column value \(q_\beta\).

This is an adversarial order of limits: first \(K\to\infty\) at each finite
\(M\), then \(M\to\infty\). It suffices to refute the universal bound. It
does not assert that the corresponding caps occur with substantial
probability in the isotropic Wilson exterior law.

### 2.4 Exact two-column Haar quadrature

The preceding obstruction can be checked without a Gibbs sampler. For
\(M=2\), write \(X=(x,xa)\), \(Y=(xg,xgb)\), and
\(c=\operatorname{Re}(ab^{-1})=\cos\theta\). Exact Haar integration of
\(g\), then of \(a,b\) at fixed \(ab^{-1}\), gives the first-coordinate
Rayleigh correlation
\[
 r_{\beta,K}=
 \frac{\displaystyle\int_0^\pi\sin^2\theta\,
 F_0(2K\cos(\theta/2))F_0(2\beta\cos(\theta/2))
 A(2\beta\cos(\theta/2))\cos(\theta/2)\,d\theta}
 {\displaystyle\int_0^\pi\sin^2\theta\,
 F_0(2K\cos(\theta/2))F_0(2\beta\cos(\theta/2))\,d\theta},
 \quad A(t)=I_2(t)/I_1(t). \tag{2.11}
\]
For completeness,
\(\operatorname{Re}g+\operatorname{Re}(a^{-1}gb)
=\operatorname{Re}[g(1+ba^{-1})]\);
the mean real part of \(g\) under that Haar tilt is
\(A(2\beta\cos(\theta/2))\cos(\theta/2)\).
The density of \(ab^{-1}\) generated by the two caps contributes the other
\(F_0\). Constants independent of \(\theta\) cancel in the displayed
normalized correlation.

At \(K=0\), \(r_{\beta,0}=A(\beta)\). At \(K\to\infty\),
\(r_{\beta,K}\to A(2\beta)\). These are exact analytic controls for the
quadrature, not claims that (2.11) equals the full odd operator norm.

For \(U(1)\), the same construction has the identical formula with
\(\sin^2\theta\) replaced by \(1\), \(F_0\) by \(I_0\), and \(A\) by
\(I_1/I_0\). Both tensorization and collective-cap locking therefore
occur in an Abelian theory. They alone are not evidence for non-Abelian
confinement.

## 3. DS2 — direct slow spectral capacity for bounded sources

Let \(T:H_Y\to H_X\) be the actual signed contraction (1.1), and
\(B=T^*T\). This is a positive semidefinite self-adjoint **operator** with
spectrum in \([0,1]\), even though its integral kernel may change sign.
For \(0\le\theta<1\), put
\[
 \Pi_\theta=\mathbf1_{(\theta,1]}(B),\qquad
 \kappa_\theta=\sup_{\lvert f\rvert\le1}
                    \|\Pi_\theta f\|_{L^2(\pi_Y)}^2. \tag{3.1}
\]
This capacity uses the true source-space probability law; it neither
renormalizes rare sectors nor ignores them.

**Theorem DS2.1.** Every \(|f|\le1\) satisfies
\[
 \boxed{\|Tf\|_2^2
 \le\theta\|f\|_2^2+(1-\theta)\kappa_\theta.} \tag{3.2}
\]
Indeed, spectral calculus gives
\(B\le\theta I+(1-\theta)\Pi_\theta\). This proof does not use a
positivity-preserving kernel for \(B\).

Suppose composable actual operators \(T_i\) have selected indices with
\(\kappa_{\theta_i}\le\varepsilon\), while unselected indices are merely
contractions. Propagate the actual terminal marker backwards; its
pointwise absolute value remains at most one by (1.1). Repeated use of
(3.2), and the contraction property at unselected indices, gives
\[
 \|T_1\cdots T_r f\|_2^2
 \le\varepsilon+(1-\varepsilon)
                \prod_{i\ {\rm selected}}\theta_i,\qquad |f|\le1. \tag{3.3}
\]
Pairing with any initial marker of norm at most one gives the square root
of this bound. If the conditional hypotheses hold only on an actual
outer event of probability at least \(1-\delta\), the unconditional
absolute amplitude is at most
\[
 \delta+(1-\delta)
 \sqrt{\varepsilon+(1-\varepsilon)\prod_i\theta_i}, \tag{3.4}
\]
when the product on the good event is bounded by the stated deterministic
number. Neither independence of good blocks nor independence of the
exterior is required.

The primary spectral-profile paper [G] motivates paying the probability
mass of localized slow behavior. Its positive Markov-semigroup theorem
is not applied to the signed kernel \(B\). Equations (3.2)--(3.4) have
their own spectral proof.

### 3.1 A localization adapter and its exact rare-mode control

If \(\Pi_\theta\) has a finite orthonormal basis \(\phi_1,\ldots,\phi_d\),
take a measurable good set \(G\), let \(p=\pi_Y(G^c)\), and set
\[
 \tau_G=\sum_{\ell=1}^d\int_G|\phi_\ell|^2d\pi_Y.
\]
For \(|f|\le1\),
\(\|\Pi_\theta(f\mathbf1_{G^c})\|\le\sqrt p\), whereas
Cauchy--Schwarz gives
\(\|\Pi_\theta(f\mathbf1_G)\|\le\sqrt{\tau_G}\). Hence
\[
 \kappa_\theta\le\min\{1,(\sqrt p+\sqrt{\tau_G})^2\}. \tag{3.5}
\]
The same proof works for countable rank when the displayed trace is
finite. For a real rank-one projector, the exact value is
\(\kappa_\theta=\|\phi_1\|_1^2\).

Here is a strictly positive continuous-state control on \(SU(2)\).
Partition Haar \(G\) into antipodal sets \(A_+,A_-=-A_+\), each of
probability \(p/2\), and a center-even complement \(C\) of probability
\(1-p\). Let \(Q_0\) be conditional averaging inside these three sets and
\[
 P_\epsilon=(1-\epsilon)Q_0+\epsilon\Pi_{\rm Haar},
 \qquad 0<\epsilon<1. \tag{3.6}
\]
Its joint Haar density is
\[
 k_\epsilon(x,y)=\epsilon+(1-\epsilon)
   \sum_{D\in\{A_+,A_-,C\}}
          \frac{\mathbf1_D(x)\mathbf1_D(y)}{\operatorname{Haar}(D)}.
\]
It is symmetric, strictly positive, and has exactly Haar marginals.
It is a continuous-group probability model with a piecewise constant
kernel, not a Wilson plaquette action. On the odd subspace its only
nonzero eigenvector is
\[
 \phi=p^{-1/2}(\mathbf1_{A_+}-\mathbf1_{A_-}),\qquad
 P_\epsilon\phi=(1-\epsilon)\phi.
\]
Thus its odd norm tends to one as \(\epsilon\downarrow0\), but its bounded
slow capacity is **exactly \(p\)**. For
\(f=\mathbf1_{A_+}-\mathbf1_{A_-}\),
\[
 \|P_\epsilon^n f\|_2^2=p(1-\epsilon)^{2n},\qquad
 \langle f,P_\epsilon^n f\rangle=p(1-\epsilon)^n. \tag{3.7}
\]
The normalized \(L^2\) source \(f/\sqrt p\) removes that small prefactor.
This expressly prevents promoting a bounded-marker theorem into an
all-source spectral-gap theorem.

In the uncapped independent Wilson reference, if
\(\theta=q_\beta^{2w}\), the odd slow projector above \(\theta\) is zero
for every \(M\). The capacity criterion therefore recognizes the direct
contraction even when the rowwise absolute Gram loss is exponentially
small in \(M\).

## 4. DS2 continuation — source-frame compression with paid leakage

The slow projector in (3.1) is not automatically computable. The following
finite-frame statement is the main practical alternative.

For each true space \(H_i=L^2(\pi_i)\), choose a finite orthonormal source
frame spanning \(V_i\), with orthogonal projection \(P_i\). Define
\[
 A_i=P_{i-1}T_iP_i,\qquad
 C_i=P_iT_i^*T_iP_i,\qquad
 R_i=(I-P_{i-1})T_iP_i. \tag{4.1}
\]
Matrices for \(A_i,C_i\) use those actual orthonormal frames. Then
\[
 \boxed{C_i-A_i^*A_i=R_i^*R_i\succeq0,\qquad
 q_i=\|A_i\|,\quad
 \epsilon_i^2=\lambda_{\max}(C_i-A_i^*A_i)=\|R_i\|^2.} \tag{4.2}
\]
The residual is measured in the **entire** output Hilbert space, not
merely in the chosen output frame.

**Theorem DS2.2.** For \(f\in V_r\),
\[
 \boxed{\|T_1\cdots T_rf\|
 \le\left[\prod_{i=1}^r q_i+
          \sum_{i=1}^r\epsilon_i\prod_{j=i+1}^r q_j\right]\|f\|.} \tag{4.3}
\]
In particular, \(q_i\le q<1\), \(\epsilon_i\le\epsilon\) imply
\[
 \|T_1\cdots T_rf\|
 \le\left[q^r+\epsilon\frac{1-q^r}{1-q}\right]\|f\|. \tag{4.4}
\]
For a general source \(f\), add
\(\|(I-P_r)f\|\) to the right side with \(f\) replaced by \(P_rf\).
One can always also use the full contraction bound \(\|f\|\).

**Proof.** Pythagoras applied to \(T_iP_i\) proves (4.2).
The exact telescoping identity is
\[
\begin{split}
T_1\cdots T_rP_r-P_0T_1P_1\cdots T_rP_r
={}&\sum_{i=1}^r
T_1\cdots T_{i-1}(I-P_{i-1})T_iP_i\\
&\hspace{22mm}\cdot T_{i+1}P_{i+1}\cdots T_rP_r .
\end{split} \tag{4.5}
\]
Every unprojected prefix has norm at most one; the projected suffix has
norm at most \(\prod_{j>i}q_j\); its residual has norm \(\epsilon_i\).
The fully projected product has norm at most \(\prod_iq_i\).
The triangle inequality proves (4.3), and a geometric sum gives (4.4).
The terminal-source error propagates through contractions. \(\square\)

This is a discrete residual error argument. The primary residual
mechanism in [B], §2 and §4, is the exact projected-equation defect and
its propagation by variation of constants. The finite, nonhomogeneous
identity (4.5) is proved here; it is not an application of a matrix
exponential theorem to a Wilson transfer.

### 4.1 What has to be measured

With input frame \(\phi_b\) and output frame \(\psi_a\),
\[
 (A_i)_{ab}
 =\mathbb E_{\mu_i}\!
       [\,\overline{\psi_a(X)}\,\xi_i(X,Y)\phi_b(Y)\,],
 \quad
 (C_i)_{bc}=\mathbb E_{\pi_{i-1}}\!
       [\,\overline{T_i\phi_b(X)}\,T_i\phi_c(X)\,]. \tag{4.6}
\]
The second expression has a correct two-conditionally-independent-draws
interpretation given \(X\). The conditioning is with the actual pair law.
No rare-class mass appears in a denominator. If one starts from
nonorthonormal observables, their Gram matrix must be computed under
\(\pi_i\) and used to orthonormalize on its nondegenerate span. Replacing
it by a Haar Gram matrix changes the problem.

Actual bounds on these finitely many entries, plus certified errors if
they are estimated numerically, can in principle certify \(q_i\) and
\(\epsilon_i\). The ordinary floating-point checks in the companion
script are not such a certificate for the interacting Wilson law.

The theorem handles rare modes by charging any accessible component
through \(C_i-A_i^*A_i\). It does not assert that the complement of the
source frame is fast. Enlarging a frame can reduce leakage but may expose
a larger \(q_i\); the tradeoff is part of the criterion.

### 4.2 Why the leakage term is indispensable

On two projective states with uniform marginals, let
\[
 T=(1-\zeta)\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
 Q=(1-\zeta)\begin{pmatrix}0&1\\1&0\end{pmatrix}
       +\zeta\begin{pmatrix}1/2&1/2\\1/2&1/2\end{pmatrix},
 \quad 0<\zeta<1.
\]
Then \(Q\) is a strictly positive actual Markov transition and
\(|T|\le Q\). It has a positive center-lifted pair law with conditional
sign mean \(T_{xy}/Q_{xy}\). For \(P=\operatorname{proj}\operatorname{span}(e_1)\),
\(PTP=0\), but \(\|(I-P)TP\|=1-\zeta\) and
\(T^{2n}P=(1-\zeta)^{2n}P\). The zero compressed matrix is not a
contraction certificate without its residual.

By contrast, a finite Peter--Weyl source subspace invariant under
independent Wilson convolution has exactly zero leakage. Its global odd
compressed norm is bounded by \(q_\beta^w\), uniformly in \(M\).
Correlated caps from §2.3 exhibit a slow odd source, so a frame containing
that source cannot have both a uniformly small compressed norm and
uniformly negligible leakage.

## 5. DS3 — the sharp envelope from three signed Gram moments

Let \(B=T^*T\) be one fixed actual Gram operator and \(f\in H\). Its positive
spectral measure \(\nu_f\) on \([0,1]\) has moments
\[
 m_j=\langle f,B^j f\rangle=\int_0^1 x^j\,d\nu_f(x),
 \qquad j=0,1,2,\ldots. \tag{5.1}
\]
The kernel of \(B\) may have either sign; positivity of this **spectral
measure** follows from self-adjoint functional calculus.

If \(m_0=0\), every moment is zero. If \(m_0=m_1\), the spectral measure
is supported at one and every moment equals \(m_0\).
In the remaining case define
\[
 a=\frac{m_1-m_2}{m_0-m_1},\qquad
 w=\frac{m_0m_2-m_1^2}{m_0-2m_1+m_2}. \tag{5.2}
\]
Then \(0\le a<1\), \(0\le w\le m_0\), and
\[
 \nu_*=(m_0-w)\delta_a+w\delta_1 \tag{5.3}
\]
has exactly the same first three moments as \(\nu_f\).

**Theorem DS3.1.** For every integer \(n\ge2\),
\[
 \boxed{m_n\le w+(m_0-w)a^n.} \tag{5.4}
\]
This is the optimal upper bound using only \(m_0,m_1,m_2\) and spectral
support in \([0,1]\): the same measure (5.3) attains it for every \(n\ge2\).

**Proof.** The denominator \(m_0-m_1=\int(1-x)d\nu_f\) is positive,
and \(a\) is the mean of \(x\) under its normalized \((1-x)\)-weighted
measure. Its strict inequality \(a<1\) follows because that measure gives
zero weight to \(x=1\). The other denominator is
\(\int(1-x)^2d\nu_f>0\). Cauchy--Schwarz gives \(w\ge0\), and
\[
 m_0-w=\frac{(m_0-m_1)^2}{m_0-2m_1+m_2}>0.
\]
These identities verify the three moment equalities in (5.3).

For \(n\ge3\), let \(P_{a,n}\) be the degree-at-most-two Hermite polynomial
agreeing with \(x^n\) and its derivative at \(a\), and with its value at
one. The Hermite remainder has sign
\[
 x^n-P_{a,n}(x)
 =\frac{(x^n)^{(3)}|_{\zeta}}{3!}(x-a)^2(x-1)\le0
 \quad (0\le x\le1)
\]
for an appropriate intermediate \(\zeta\); equality holds at the
interpolation nodes. For \(n=2\), \(P_{a,2}=x^2\).
Integrating the majorant against either moment-matched measure proves
(5.4); integrating against \(\nu_*\) proves sharpness. \(\square\)

The primary mechanism is moment-polynomial duality [M], §2: a polynomial
majorizing an objective bounds its expectation using only specified
moments. The explicit Hermite majorant and matching two-atom extremizer
above give the entire proof; no general strong-duality interior
assumption is needed.

### 5.1 What the unexcluded mass means

For a pure spectral mode at \(\lambda<1\), \(a=\lambda,w=0\), and (5.4)
is its exact exponential decay. For
\[
 \nu=(m_0-p)\delta_\lambda+p\delta_1,
\]
it returns \(w=p\) exactly. Three moments do not exclude that small
eigenvalue-one mass. The bound retains it explicitly instead of calling
a small initial average a spectral gap.

The same inequality remains valid after averaging over the actual
exterior: the averaged positive spectral measures form a positive
measure on \([0,1]\) with averaged moments. The averaged \(B^n\)
observable is then bounded using those averaged moments. This is not an
independent resampling of the exterior between powers.

### 5.2 A stable version with uncertain moments

The rational parameters in (5.2) can be ill-conditioned when
\(m_0-m_1\) is tiny. For any fixed \(a\in[0,1)\), define
\[
 c=\frac{1-a^n-na^{n-1}(1-a)}{(1-a)^2},\qquad
 P_{a,n}(x)=a^n+na^{n-1}(x-a)+c(x-a)^2
           =p_0+p_1x+p_2x^2. \tag{5.5}
\]
It is the same pointwise majorant, regardless of whether \(a\) was
chosen from the moments. If rigorous estimates give
\(|m_j-\widetilde m_j|\le e_j\), then
\[
 m_n\le\sum_{j=0}^2p_j\widetilde m_j+
                       \sum_{j=0}^2|p_j|e_j. \tag{5.6}
\]
This formulation separates uncertainty from optimization of \(a\).
The companion script uses exact rational checks and floating-point
diagnostics; it does not manufacture certified Wilson moment intervals.

### 5.3 Gram powers cannot silently replace physical composition

For a nonnormal transfer, \((T^*T)^n\) need not control \(T^n\) in the
way one obtains for a self-adjoint repeated transfer. A two-state example
with uniform marginals and \(|T|\le Q\), \(Q\) the swap transition, is
\[
 T=\begin{pmatrix}0&q\\1&0\end{pmatrix},\quad
 B=\begin{pmatrix}1&0\\0&q^2\end{pmatrix},\quad 0<q<1.
\]
For the normalized vector \(f=e_2\), one has
\[
 \langle f,B^nf\rangle=q^{2n},
 \qquad \|T^2f\|^2=q^2>q^4. \tag{5.7}
\]
Thus reading the \(B^2\) moment as the actual two-step squared amplitude
would already be false. One can add a small positive Markov background
and scale \(T\) to obtain a strictly positive lifted-law version without
removing the discrepancy.

Equation (5.4) applies to repeated **the same Gram operator**, including
an actually specified alternating posterior experiment. Physical-time
use requires a separately justified repeated self-adjoint transfer, or
another correct composition identity. The nonhomogeneous source-frame
theorem (4.3) is available without that identification.

## 6. What this advances, and the exact remaining Wilson input

The independent-column redundancy obstruction now has a direct spectral
response: product even caps preserve dimension-free odd contraction, and
actual source frames can measure signed contraction without converting
the kernel to its rowwise absolute value. The correlated-cap countermodel
shows exactly why an arbitrary exterior cannot be replaced by the
product reference. The rare-mode example shows why a useful bounded
marker can be controlled while an all-source norm remains almost one.
The moment theorem quantifies the slow mass that finite spectral
information leaves unresolved.

To use these statements in the original isotropic model, a sufficient
new task is to construct geometrically specified actual source spaces
\(V_i(\omega)\) and prove, under the **actual** outer law:

1. The chosen terminal physical markers have a controlled distance to
   \(V_r\), with the necessary source family explicitly stated.
2. Enough mesoscopic blocks have a direct compressed norm \(q_i<1\).
3. The exact actual residuals
   \(C_i-A_i^*A_i\) are small enough that
   \(\sum_i\epsilon_i\prod_{j>i}q_j\) is small.
4. If the intended conclusion is a physical gap, source completion,
   physical-time transfer identification, spatial extension, and the
   continuum limit must still be proved.

Alternatively, one can pay the actual bounded-source capacity
\(\kappa_{\theta_i}\) in (3.3). Neither alternative is implied by weak
local curvature, noncommuting anchors, a favorable cap in a surrogate
law, or a small single averaged moment. The scale obstruction for short
Wilson bands from ETD29 remains in force.

The results in §§2--5 also hold in suitable Abelian examples. A
non-Abelian mechanism would have to enter through actual holonomy,
representation coupling, and source-compatible estimates on \(A_i,C_i\)
or \(\kappa_{\theta_i}\); it is not supplied by abstract Hilbert-space
compression alone.

## 7. Primary reading and provenance

* **[P]** Rémi Peyre, *Tensorizing maximal correlations*, arXiv:1004.1602v2.
  Read Theorem 1.1.19 and its independent-product proof, and the conditional
  correlation warnings/definitions in §3.1. The more general
  conditional-correlation theorem 3.3.1 was inspected as a possible
  future adapter, but no actual Wilson bounds on all its partial
  conditionings are claimed.
  <https://arxiv.org/pdf/1004.1602>
* **[A]** Venkat Anantharam, Amin Gohari, Sudeep Kamath, Chandra Nair,
  *On Maximal Correlation, Hypercontractivity, and the Data Processing
  Inequality studied by Erkip and Cover*, arXiv:1304.6133.
  Read its finite-alphabet true-marginal singular-value description and
  Theorem 2, including the Kronecker-product proof and attribution of
  independent tensorization to Witsenhausen.
  <https://arxiv.org/pdf/1304.6133>
* **[G]** Sharad Goel, Ravi Montenegro, Prasad Tetali,
  *Mixing Time Bounds via the Spectral Profile*, EJP 11 (2006), 1--26;
  arXiv:math/0505690. Read restricted eigenvalues and the spectral
  profile definition, Theorem 2.1, and its Markov-semigroup proof.
  The probability-localization principle motivates §3; its theorem is
  not invoked for a signed kernel.
  <https://arxiv.org/pdf/math/0505690>
* **[B]** Mike A. Botchev, Volker Grimm, Marlis Hochbruck,
  *Residual, Restarting, and Richardson Iteration for the Matrix
  Exponential*, SISC 35 (2013), A1376--A1397,
  DOI 10.1137/110820191. Read the exact projected residual in §2 and the
  variation-of-constants error formula (4.2), Lemma 4.1 and its proof.
  The discrete residual theorem here has an explicit independent proof.
  <https://na.math.kit.edu/download/papers/BotchevGrimmHochbruck-2013.pdf>
* **[M]** Dimitris Bertsimas, Ioana Popescu,
  *Optimal Inequalities in Probability Theory: A Convex Optimization
  Approach*, SIAM J. Optim. 15 (2005), 780--804,
  DOI 10.1137/S1052623401399903. Read the moment primal/dual in §2,
  weak-duality proof, and the univariate polynomial formulation.
  <https://web.mit.edu/~dbertsim/www/papers/ioana/Optimal-inequalities-in-probability-theory-A-convex-optimization-approach-SIAM15.pdf>

The source returns and numerical outcomes are separately recorded in
`DIRECT-LEDGER.md` and `direct_signed_checks.log`.
