# ETD30-W — Shared word, weighted center capacity and conditional fibers

Date: 2026-12-08. Supplied active baseline:
`e3581554d0722292821d91de3c0fea03be494dde`.

**Status: PROVED-DRAFT under the hypotheses below.** This is an additive
mathematical research note. Its finite exact and floating checks do not establish
the required four-dimensional Wilson input law. No external-model review or
Lean kernel replay is claimed.

**Gate:** `P1-ACTUAL-WORD-FIBER-SIGNED-CAPACITY`. The question is whether an
actual, fully weighted conditional Wilson integral contains a center-contracting
word channel. The independent two-commutator channel from ETD28 is a useful
reference, but neither a common terminal weight nor correct input marginals
permits discarding weights on the internal word variables.

The new results are an exact shared-generator channel, a non-Haar input family
with sharp center capacity, and an admission theorem that allows genuine
correlations in directions invisible to the word. The final admission price is
an actual conditional fiber weight or actual posterior subkernel mass. It is
not an average absolute Gram overlap.

## 1. Conventions and the quantity that survives arbitrary terminal weights

Let \(G=SU(2)\), with probability Haar measure. Write

\[
[P,Q]=PQP^{-1}Q^{-1},\qquad
w(P,Q,R)=[P,Q][P,R].
\]

The irreducible representation of **dimension** \(n\geq1\) has character

\[
\chi_n(\alpha)=\frac{\sin(n\alpha)}{\sin\alpha},\qquad
\chi_n(-U)=(-1)^{n-1}\chi_n(U).
\]

Thus even \(n\), rather than odd \(n\), are the center-odd representations.
All series below include every representation. A finite character test by
itself is never used to establish center symmetry.

For a density \(p\geq0\), define its center capacity by

\[
q(p)=\mathop{\rm ess\,sup}_{U:p(U)+p(-U)>0}
 \frac{|p(U)-p(-U)|}{p(U)+p(-U)}.
\tag{W.1}
\]

For any common measurable terminal weight \(\Phi\geq0\), with finite nonzero
pooled mass, set

\[
Z_+=\int\Phi(U)p(U)\,dU,\qquad
Z_-=\int\Phi(U)p(-U)\,dU.
\]

Then 

\[
\frac{|Z_+-Z_-|}{Z_++Z_-}\leq q(p).
\tag{W.2}
\]

This follows by integrating the pointwise inequality in (W.1) against
\(\Phi\). The source need not be a class function. Conversely, measurable
terminal weights can localize on sets approaching the essential supremum, so
this is the relevant uniform constant for the unrestricted common-source
problem. Unequal original sector priors must be retained as weights; (W.2)
does not erase them.

## 2. ETD30-W1 — Reusing a generator can give exact center cancellation

**Theorem W1 (shared Haar generator).** If \(P,Q,R\) are independent Haar
variables, the law of \(w=[P,Q][P,R]\) is central and center-even. Its character
moments and its \(L^2(G)\) density are

\[
\mathbb E\chi_n(w)=
\begin{cases}n^{-2},&n\text{ odd},\\0,&n\text{ even},\end{cases}
\qquad
p_{\rm sh}(U)=\sum_{n\ {
m odd}}\frac{\chi_n(U)}{n^2}.
\tag{W.3}
\]

In particular its center capacity is zero, for every common nonnegative
terminal weight satisfying the finite-mass condition.

**Proof.** Conditional Schur averaging gives, as a full matrix identity,

\[
\mathbb E_Q\rho_n([P,Q])=\frac{\chi_n(P)}n\rho_n(P).
\tag{W.4}
\]

Conditional independence of \(Q,R\) therefore gives

\[
\mathbb E[\rho_n(w)\mid P]
=\frac{\chi_n(P)^2}{n^2}\rho_n(P^2),
\quad
\mathbb E\chi_n(w)
=\frac1{n^2}\int\chi_n(P)^2\chi_n(P^2)\,dP.
\tag{W.5}
\]

The elementary SU(2) character identities are

\[
\chi_n(P)^2=\sum_{j=0}^{n-1}\chi_{2j+1}(P),\qquad
\chi_n(P^2)=\sum_{j=0}^{n-1}(-1)^{n-1-j}\chi_{2j+1}(P).
\tag{W.6}
\]

They follow from the sine formula, or from the Clebsch–Gordan rule. Character
orthogonality reduces the integral in (W.5) to an alternating sum, equal to
one for odd \(n\) and zero for even \(n\). Simultaneous conjugation of the three
Haar variables proves centrality. Since irreducible characters determine a
central measure, the vanishing of all center-odd moments proves the claimed
center symmetry. The coefficients in (W.3) are square summable, so the
character series defines an \(L^2\) density. Uniqueness identifies it with
the positive word law. This argument does not claim uniform convergence at
the center. \(\square\)

The product contains two commutators, but it is not the independent genus-two
surface word. Its coefficients and its exact cancellation differ from that
reference. This shared-word result is counted once in the ETD30 ledger;
the geometry agent's independent derivation/check is a same-team cross-check,
not a second event or independent-model certification.

### W1b. Orientation is a substantive hypothesis

For independent Haar \(P,Q,R\), the reverse-generator word

\[
w_{\rm rev}=[P,Q][P^{-1},R]
\]

has the **single-commutator** law:

\[
\mathbb E\chi_n(w_{\rm rev})=\frac1n.
\tag{W.7}
\]

Indeed, conditional matrix averaging gives
\(\mathbb E[\rho_n(w_{\rm rev})\mid P]
=\chi_n(P)^2 I/n^2\), followed by orthogonality. There is also a direct
Nielsen-variable identity. Set \(S=Q^{-1}P^{-1}R\); then

\[
w_{\rm rev}=(PQ)[P^{-1},S](PQ)^{-1}.
\tag{W.8}
\]

The transformation preserves the product Haar law of \(P,Q,R\). The character
identity in (W.7), centrality, and uniqueness finish the argument. For an
actual input weight \(H(P,Q,R)\), the transformed weight is
\(H(P,Q,PQS)\); discarding it would be a change of model.

The source mechanisms here are the Schur average and Nielsen preservation
under **product Haar**, read in Kopp–Wiltshire-Gordon [S1] and Magee–Puder
[S2]. Neither source asserts the weighted Wilson law needed below.

## 3. ETD30-W2 — A solvable non-Haar family and a sharp weighted obstruction

Let \(P\) have the central density

\[
a_\epsilon(P)=1+\epsilon\chi_3(P),\qquad
-\frac13\leq\epsilon\leq1,
\tag{W.9}
\]

relative to Haar, while \(Q,R\) remain independent Haar conditional on \(P\).
It is a normalized nonnegative density because
\(\chi_3(P)=4(\operatorname{Re}P)^2-1\in[-1,3]\).
For \(-1/3<\epsilon<1\) it is strictly positive.

**Theorem W2 (exact weighted channel).** The output density \(p_\epsilon\)
satisfies

\[
\mathbb E_\epsilon\chi_n(w)=
\begin{cases}n^{-2},&n\text{ odd},\\\epsilon n^{-2},&n\text{ even},\end{cases}
\quad
q(p_\epsilon)=|\epsilon|.
\tag{W.10}
\]

Consequently every common nonnegative terminal weight has class bias at most
\(|\epsilon|\). This exact bound is stronger than a general bound obtained
only from the oscillation of the input likelihood ratio.

**All-representation computation.** For any normalized central input \(a\),
(W.5) becomes

\[
\mathbb E_a\chi_n(w)
=\frac1{n^2}\int a(P)\chi_n(P)^2\chi_n(P^2)\,dP.
\tag{W.11}
\]

Let \(F_n=\chi_n^2\chi_n(P^2)\). Equation (W.6) shows that its trivial
character coefficient is \(1\) for odd \(n\) and \(0\) for even \(n\).
Its \(\chi_3\) coefficient is \(0\) for odd \(n\) and \(1\) for even \(n\).
To verify the latter for all \(n\geq2\), fix \(b=2j+1\) in the second sum
of (W.6). In the product with the first sum, the number of admissible
characters producing \(\chi_3\) is one at \(j=0\), two at \(j=n-1\), and
three at each interior \(j\). This is the Clebsch–Gordan rule

\[
\chi_a\chi_b=
\sum_{c=|a-b|+1,\ |a-b|+3,\ldots,a+b-1}\chi_c.
\tag{W.12}
\]

Thus the coefficient is
\((-1)^{n-1}+3\sum_{j=1}^{n-2}(-1)^{n-1-j}+2\), which is one for even
\(n\) and zero for odd \(n\). The case \(n=1\) is immediate. Inserting
these two coefficients in (W.11) proves the moments in (W.10).

### A positive law identifies the full density and controls every source

Let \(X,Y,Z\) be independent Haar variables, and let \(r\) be the density of
\(-X^2Y^2Z^2\). The SU(2) Frobenius–Schur indicator is
\(\nu_n=(-1)^{n-1}\). Therefore

\[
\mathbb E\rho_n(X^2)=\frac{\nu_n}{n}I,
\quad
\mathbb E\chi_n(-X^2Y^2Z^2)=\frac1{n^2}.
\tag{W.13}
\]

The square-word/indicator formulas are the source mechanism read in [S1,
Theorem 3.1 and Section 4] and [S2, Theorem 1.1]. The SU(2) indicator also
follows directly by integrating (W.6). Square summability and central
uniqueness give

\[
r(U)=\sum_{n\geq1}\frac{\chi_n(U)}{n^2},\qquad
p_\epsilon(U)=r^+(U)+\epsilon r^-(U),
\quad
r^\pm(U)=\frac{r(U)\pm r(-U)}2.
\tag{W.14}
\]

In particular \(|r^-|\leq r^+\) because \(r\geq0\). Consequently

\[
\frac{|p_\epsilon(U)-p_\epsilon(-U)|}
{p_\epsilon(U)+p_\epsilon(-U)}
=|\epsilon|\frac{|r(U)-r(-U)|}{r(U)+r(-U)}
\leq|\epsilon|.
\tag{W.15}
\]

This proves the source-uniform upper bound without inferring positivity from
a truncated Fourier series.

### Sharpness and a bounded smooth center-even input with capacity one

For an eigenangle \(0<\theta<\pi\), absolute convergence of the numerator
series in (W.14) gives

\[
r(\theta)=\frac{\operatorname{Cl}_2(\theta)}{\sin\theta},\qquad
\operatorname{Cl}_2(\theta)=\sum_{n\geq1}\frac{\sin(n\theta)}{n^2}
=-\int_0^\theta\log(2\sin(t/2))\,dt.
\tag{W.16}
\]

The integral identity follows by Abel regularization of
\(-\log(1-z)=\sum z^n/n\), followed by integration and the convergent
limit. It implies

\[
r(\theta)=1-\log\theta+O(\theta^2|\log\theta|),\qquad
r(\pi-\theta)\longrightarrow\log2
\quad(\theta\downarrow0).
\tag{W.17}
\]

Here \(\operatorname{Cl}_2(\pi)=0\) and its derivative at \(\pi\) is
\(-\log2\). Hence the ratio on the right of (W.15), without
\(|\epsilon|\), tends to one on open neighborhoods of \(I\). This proves
the essential-supremum equality in (W.10). Terminal indicators of sufficiently
small neighborhoods approach this bound; no point mass terminal is needed.

At \(\epsilon=1\),

\[
a_1(P)=1+\chi_3(P)=\chi_2(P)^2=4(\operatorname{Re}P)^2\leq4,
\qquad p_1=r,\qquad q(p_1)=1.
\tag{W.18}
\]

This input is smooth, bounded and center-even, although it vanishes on one
conjugacy class. Thus center-even internal weights do not imply a
source-uniform strict contraction. The strictly positive smooth densities
\(a_{1-\delta}\), \(0<\delta<1\), have capacity \(1-\delta\), also ruling
out a universal constant \(q<1\) over this bounded family without a uniform
lower-bound or other quantitative hypothesis.

Already the fundamental character detects the defect:

\[
\chi_2(P)^2\chi_2(P^2)=\chi_3(P)+\chi_5(P),\qquad
\mathbb E_a\chi_2(w)=\frac{\mathbb E_a\chi_3(P)+\mathbb E_a\chi_5(P)}4.
\tag{W.19}
\]

For (W.9) this is \(\epsilon/4\). The relevant residual is not the
center-odd part of the input \(P\)-density: the entire family (W.9) is
center-even. In fact \(w(-P,Q,R)=w(P,Q,R)\) pointwise, so the center-odd
part of any integrable \(P\)-weight has exactly zero pushforward. The
surviving center-even modes, including \(\chi_3\) and \(\chi_5\), must be
controlled. The conjugacy-angle reflection criterion is derived separately
in `ANGLE-PAIRING.md`; its event count is not repeated here.

## 4. ETD30-W3 — Independent conjugacy images suffice; full input independence does not

For fixed \(P\), write \(C(P)=\{h:hP=Ph\}\) for its centralizer. The map

\[
Q\longmapsto QP^{-1}Q^{-1}
\]

depends only on the right coset \(Q C(P)\). For noncentral \(P\), its
uniform conjugacy-class distribution is the usual uniform sphere of axes.
At central \(P\) the conjugacy class is a singleton.

**Theorem W3a (conditional quotient admission).** Suppose \(P\) has a central
density \(a\). Given \(P\), suppose the two variables

\[
V=QP^{-1}Q^{-1},\qquad V'=RP^{-1}R^{-1}
\]

are independent and each has the uniform probability measure on the
conjugacy class of \(P^{-1}\). Then (W.5) and (W.11) hold. In particular,
if \(a=a_\epsilon\), the output has exactly the density \(p_\epsilon\)
and capacity \(|\epsilon|\).

**Proof.** Write \(w=PVPV'\). The average of \(\rho_n(V)\) on its
conjugacy class is \(\chi_n(P)I/n\). Independent conditional averaging of
the two images gives (W.5). Centrality follows from the central law of \(P\)
and the invariant conditional image laws. The preceding character and
positivity arguments then apply. \(\square\)

The full variables \(Q,R\) may be correlated, non-Haar and dependent on
their cosets through their centralizer coordinates. Only the joint law of
the two displayed conjugacy images is specified. Separate uniform image
marginals are insufficient: root's strictly positive three-variable
counterexample in `ANGLE-PAIRING.md` retains even pairwise Haar input laws.
Gauge covariance alone also does not imply the conditional independence in
this theorem.

### W3b. An explicit positive and center-even correlated family

For noncentral \(P\), let \(\mathbf n_P=\operatorname{Im}P/|\operatorname{Im}P|\).
For \(Q=(q_0,\mathbf q)\in S^3\), define

\[
f_P(Q)=q_0^2-(\mathbf q\cdot\mathbf n_P)^2,\qquad |f_P(Q)|\leq1.
\tag{W.20}
\]

Set \(f_P=0\) at the Haar-null central inputs. The density

\[
H_{\epsilon,\kappa}(P,Q,R)
=a_\epsilon(P)\{1+\kappa f_P(Q)f_P(R)\},
\qquad |\kappa|<1,
\tag{W.21}
\]

relative to threefold Haar is positive for interior \(\epsilon\), normalized,
invariant under simultaneous conjugation and under each input's center flip.
Nevertheless, for \(\kappa\ne0\), \(Q,R\) are not conditionally independent.
In fact

\[
\mathbb E[f_P(Q)f_P(R)\mid P]=\frac{\kappa}{36}
\tag{W.22}
\]

at almost every \(P\). The marginals have mean zero and
\(\int f_P(Q)^2\,dQ=1/6\), by the fourth moments of a uniform \(S^3\)
coordinate pair.

To see why the output is unchanged, put
\(h_\phi=(\cos\phi,\mathbf n_P\sin\phi)\in C(P)\).
Right multiplication rotates the two real coordinates \(q_0\) and
\(\mathbf q\cdot\mathbf n_P\). Therefore

\[
\int_{C(P)}f_P(Qh)\,dh=0.
\tag{W.23}
\]

Averaging (W.21) over the two centralizer fibers gives exactly
\(a_\epsilon(P)\), for each pair of cosets. Its quotient law thus satisfies
W3a, and its output is \(p_\epsilon\). This is a concrete correlated input
family; it does not claim that Wilson interactions have this form.

## 5. Exact removal of invisible fiber weights and the actual residual

Define the positive centralizer averaging operator

\[
(\mathcal F L)(P,Q,R)
=\int_{C(P)^2}L(P,Qh,Rk)\,dh\,dk.
\tag{W.24}
\]

It preserves the measure
\(d\mu_0=a_\epsilon(P)\,dP\,dQ\,dR\). Since
\(w(P,Qh,Rk)=w(P,Q,R)\), Haar invariance and Fubini give, for every
nonnegative test function \(\varphi\),

\[
\int\varphi(w)L\,d\mu_0
=\int\varphi(w)\mathcal F L\,d\mu_0.
\tag{W.25}
\]

This is exact integration along a subgroup of the word fiber. Arbitrarily
large variations of \(L\) in those invisible directions need not be paid
by a pointwise comparison on the full \(G^3\).

Let \(z\) denote all retained exterior information. Suppose an actual
conditional integral has a proved coordinate representation

\[
Z_s=\int d\nu(z)\int d\mu_0(P,Q,R)
 \Phi_z(s\,w(P,Q,R))\,L_s(z,P,Q,R),\qquad s\in\{+1,-1\},
\tag{W.26}
\]

where \(\Phi_z\geq0\) is common, all actual internal interactions and
sector-dependent factors are retained in \(L_s\geq0\), and
\(0<Z_++Z_-<\infty\). No independence statement about the actual Wilson
law is made by using the reference measure \(\mu_0\). For the comparison
below take \(-1/3<\epsilon<1\), so \(q_0=|\epsilon|<1\).

On the compact standard Borel spaces involved, disintegration gives

\[
g_s(z,V)=\mathbb E_{\mu_0}[L_s(z,\cdot)\mid w=V],\qquad
r_s(z,U)=g_s(z,sU).
\]

These conditional densities are defined almost everywhere, not by assigning
an ad hoc uniform distribution to a possibly singular level set. The change
of measure identity, justified in [S3, Theorem 3], is

\[
Z_s=\int\Phi_z(U)\,p_\epsilon(sU)\,r_s(z,U)\,dU\,d\nu(z).
\tag{W.27}
\]

Equation (W.25) further proves

\[
g_s(z,V)
=\mathbb E_{\mu_0}[\mathcal F L_s(z,\cdot)\mid w=V].
\tag{W.28}
\]

Thus the residual that matters can be computed after exact centralizer
averaging. It is still a full \(SU(2)\)-valued output density. For a
noncentral conditional exterior weight, scalar character moments alone
cannot certify it. Root's directional-source counterexample in
`ANGLE-PAIRING.md` is an explicit regression control for this distinction.

### W3c. A quantitative actual posterior admission condition

Use the **actual** pooled probability measure

\[
d\widehat\mu(z,U)=\frac{\Phi_z(U)
 [p_\epsilon(U)r_+(z,U)+p_\epsilon(-U)r_-(z,U)]}
 {Z_++Z_-}\,dU\,d\nu(z).
\tag{W.29}
\]

On a good set \(G_0\), suppose \(r_\pm\) are positive and finite and

\[
\left|\log\frac{r_+}{r_-}\right|\leq\Delta,
\qquad \widehat\mu(G_0^c)\leq e_{\rm bad}.
\tag{W.30}
\]

Then

\[
\boxed{\quad
\frac{|Z_+-Z_-|}{Z_++Z_-}
\leq e_{\rm bad}+(1-e_{\rm bad})
\tanh\!\left(\operatorname{arctanh}q_0+\frac\Delta2\right).
\quad}
\tag{W.31}
\]

**Proof.** Put
\(\xi_0=(p_\epsilon(U)-p_\epsilon(-U))/(p_\epsilon(U)+p_\epsilon(-U))\)
and \(\delta=(r_+-r_-)/(r_++r_-)\). The exact local actual sign is

\[
\xi=\frac{\xi_0+\delta}{1+\xi_0\delta},\qquad
b=\int\xi\,d\widehat\mu.
\tag{W.32}
\]

On \(G_0\), \(|\xi_0|\leq q_0\) and \(|\delta|\leq\tanh(\Delta/2)\).
The increasing fractional-linear formula gives the constant in (W.31).
On its complement \(|\xi|\leq1\). Integrating proves the result.
\(\square\)

The scalar comparison in (W.31) extends the inherited ETD28 posterior
formula by providing an explicit input-fiber operator and exact nonproduct
admissible laws. Its bound is not a proof that the residual is small in
Wilson theory. The exceptional probability in (W.30) cannot be evaluated
under the bare Haar reference or an unweighted source distribution.

### W3d. A positive subkernel alternative

Suppose \(0\leq L_s^{\rm good}\leq L_s\) and their conditional word-fiber
averages satisfy

\[
\mathbb E_{\mu_0}[L_s^{\rm good}(z,\cdot)\mid w=sU]=c(z,U)
\quad\text{for both }s,
\tag{W.33}
\]

with the same \(c\geq0\). Let \(M_{\rm good}\) be their pooled mass after
the exact exterior and terminal weighting in (W.26), and define
\(\alpha=M_{\rm good}/(Z_++Z_-)\). Then

\[
\boxed{\quad |b|\leq1-(1-q_0)\alpha.\quad}
\tag{W.34}
\]

The good pair has capacity at most \(q_0\), by (W.27) and its common fiber
weight. The nonnegative remainder has bias at most one. Adding their
unnormalized signed masses proves (W.34). This pays only an actual
posterior subkernel mass and allows arbitrary interactions in the
remainder. Proving an adequate \(\alpha\) for the required Wilson source
family remains an open quantitative task.

## 6. Controls, evidence and the surviving physical gap

- **Abelian control:** for \(U(1)\), both commutators are identically one.
  The shared-word cancellation is consequently absent. These compact-group
  identities do distinguish a non-Abelian algebraic mechanism; that alone
  is not four-dimensional confinement or a mass gap.
- **Internal-weight control:** (W.18) rules out replacing arbitrary
  center-even input weights by a common terminal weight.
- **Joint-law control:** the positive family (W.21) shows that some genuine
  correlations are harmless; root's `R=PQE` family shows that even exact
  pairwise Haar laws can conceal harmful three-variable dependence.
- **Source control:** centrality is needed when scalar characters are
  used to identify a whole output measure. Full conditional residuals in
  (W.27)–(W.33) retain directional sources and exterior alignments.
- **Scale control:** word length, independent auxiliary samples and
  conjugacy averaging do not define a physical time. No density, source
  coverage, transfer normalization or continuum matching theorem follows
  from these identities.

`weighted_word_checks.py` verifies exact Clebsch–Gordan coefficients and a
free-word identity, then independently checks continuous Haar integrals,
the positive correlated family and the density formula numerically. Only
the finite integer/free-group checks are exact certificates. The floating
parts are numerical diagnostics; no interacting Wilson Gibbs chain is run.

The next admissible physical move is to construct (W.26) from actual link
coordinates, preserving every incident plaquette and source, and then prove
either the full residual condition (W.30) or the posterior mass (W.33)–(W.34)
at the required physical scale. The word identities remove unnecessary
full-input independence, but do not pay those actual-law costs.

## Sources and exact use

**[S1]** G. Kopp and J. Wiltshire-Gordon, *Word-induced measures on compact
groups*, arXiv:1102.4353.
<https://arxiv.org/pdf/1102.4353>.
Read Proposition 2.2, Lemma 2.4, Theorem 3.1, Lemmas 3.2–3.3 and Theorem
4.1 with the adjacent proofs. Used: product-Haar changes of generators,
Schur averaging and square-word/Frobenius–Schur formulas. No weighted Wilson
theorem is attributed to the paper.

**[S2]** M. Magee and D. Puder, *Surface Words are Determined by Word
Measures on Groups*, arXiv:1902.04873v2, 8 May 2019.
<https://arxiv.org/pdf/1902.04873>.
Read the introduction, Theorem 1.1 and Fact 1.2. Used: exact independent
surface-word and square-word formulas, and the distinction between a word
and its Haar law. The new shared and weighted formulas are derived here.

**[S3]** J. T. Chang and D. Pollard, *Conditioning as disintegration*,
Statistica Neerlandica 51 (1997), 287–317,
<https://doi.org/10.1111/1467-9574.00056>.
Readable complete author-paper mirror:
<https://www.cs.tufts.edu/comp/150FP/archive/david-pollard/ConditioningAsDisintegration.pdf>.
Read Theorems 1–3, their stated hypotheses, proofs of Theorems 2–3,
and the compact-space existence/uniqueness argument in the appendix.
Used: the pushforward of a weighted measure has the conditional fiber
mean as Radon–Nikodym density. The posterior bounds above are derived here.

Discovery records, public three-laboratory method artifacts, access
limitations and the nonduplicated three-event ledger are in `WORD-LEDGER.md`.
