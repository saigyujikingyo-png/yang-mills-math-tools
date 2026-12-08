# JR5 — Entropy and thermal Sobolev budgets do not ensure conditional mixing

Status: explicit continuous Wilson-conditional counterexample.
This concerns source tilts inside a block. It neither changes the
unweighted Wilson dynamics nor refutes a physical mass gap.

Use the same coherent actual law \(p_\beta\) as JR4. Write
\(r_u=\beta(1-n\cdot u)\), \(r_v=\beta(1-n\cdot v)\).
Choose fixed nonzero nonnegative smooth functions
\(\eta_+,\eta_-\leq1\) supported respectively in two disjoint
compact intervals \(I_+,I_-\subset(0,\infty)\), for example inside
\((1/5,2/5)\) and \((3/5,4/5)\). Define

\[
 F_\beta(u,v)=
 \eta_+(r_u)\eta_+(r_v)+\eta_-(r_u)\eta_-(r_v).              \tag{1}
\]

These radii are functions of the actual coherent staple projections.
They are scalar quantities under simultaneous gauge rotation of the
link and staple coordinates. The statement only needs this exact
frozen-exterior conditional; no typical-exterior or physical
time-slice source admission is inferred.

## Exact common information

Under \(p_\beta^{F_\beta}\), the pair is supported on

\[
 (r_u,r_v)\in I_+\times I_+
       \ \cup\ I_-\times I_- .
\]

Both components have strictly positive probability for sufficiently
large \(\beta\). Their component label \(C\) is measurable from either
link separately. Centering and normalizing its indicator produces
nonconstant \(f(u),g(v)\) with \(f(u)=g(v)\) almost surely. Thus

\[
 \boxed{\ q(p_\beta^{F_\beta})=1. \ }                       \tag{2}
\]

This conclusion follows by an explicit normalized test, so no
infinite-dimensional converse about attaining a norm supremum is
needed.

## The actual entropy and energy costs stay bounded on the thermal scale

The rescaled pair law converges to the positive Gaussian with
precision \(\begin{psmallmatrix}6I&-I\\-I&6I\end{psmallmatrix}\).
The exact global coercivity identity (JR3, (7)) supplies dominated
convergence. Each bump product has a nonzero limiting squared norm.
Consequently, for some constants \(c,c_+,c_->0\) and all sufficiently
large \(\beta\),

\[
 E_{p_\beta}F_\beta^2\geq c,\qquad
 E_{p_\beta}[\eta_\pm(r_u)^2\eta_\pm(r_v)^2]\geq c_\pm.
                                                               \tag{3}
\]

Since the two supports are disjoint, \(0\leq F_\beta\leq1\).
The exact normalized density ratio is bounded by \(1/c\); hence

\[
 D(p_\beta^{F_\beta}\Vert p_\beta)\leq\log(1/c).             \tag{4}
\]

There is also a uniform thermal-scale source energy bound:

\[
 \frac{E_{p_\beta}(|\nabla_uF_\beta|^2+
                         |\nabla_vF_\beta|^2)}
      {\beta E_{p_\beta}F_\beta^2}\leq C_\eta.              \tag{5}
\]

Indeed, wherever a derivative of a bump is nonzero,
\[
 |\nabla_u r_u|^2=\beta^2[1-(n\cdot u)^2]
     =2\beta r_u-r_u^2\leq2\beta\sup(I_+\cup I_-).
\]
The fixed bump derivatives are bounded; (3) pays the normalizer.
Thus (2) coexists with both (4) and (5). At any fixed sufficiently
large \(\beta\) the unscaled Sobolev energy is finite as well.
We do not assert a bound on that unscaled energy uniform in
\(\beta\), nor failure at an arbitrarily small prescribed budget.

## Strictly positive smooth sources still have no uniform reserve

Put \(F_{\beta,\epsilon}=F_\beta+\epsilon\), \(0<\epsilon\leq1\).
Its density is positive everywhere. The entropy and the normalized
energy in (4)--(5) remain bounded by constants independent of
\(\epsilon,\beta\): the numerator of the gradient cost is unchanged,
the norm is at least \(c\), and the amplitude is at most two.

Let \(g(u)\) be \(+1\) on \(r_u\in I_+\), \(-1\) on
\(r_u\in I_-\), and zero elsewhere. The law is symmetric under
interchanging \(u,v\), so these tests have equal mean and variance.
On the support of \(F_\beta\), \(g(u)=g(v)\); on its complement the
tilted density has numerator exactly \(\epsilon^2\).
Equations (3) ensure a uniform positive lower bound on the test
variance for small \(\epsilon\). It follows that

\[
 E_{\beta,\epsilon}[g(u)-g(v)]^2\leq4\epsilon^2/c,\qquad
 1-q(p_\beta^{F_{\beta,\epsilon}})\leq C\epsilon^2.          \tag{6}
\]

For each fixed \(\beta,\epsilon>0\), compactness and positivity
give \(q<1\). Equation (6) proves that this strictness is not
uniform over sources satisfying these entropy and thermal
Sobolev budgets. The issue is a small bridge between source-selected
components, not a divergent average energy or a tiny class mass.

## Consequence for the next gate

The fixed-degree compactness in JR3 has substantive content.
A generic entropy budget such as MC3, or a mean derivative budget,
cannot replace its source-space hypothesis for conditional operator
contraction. To pass to a full source completion one needs a
quantitative bridge/irreducibility estimate, a paid representation
tail, or a direct physical-operator argument such as PT4--PT5.
The last option addresses the original operator without tilting its
joint kernel separately by every test source.

## Primary proof actually inspected

S. Beigi, O. Etesami and A. Gohari, *Deterministic Randomness
Extraction from Generalized and Distributed Santha--Vazirani
Sources*, ECCC TR14-179 (2014),
https://eccc.weizmann.ac.il/report/2014/179/download/:
§3.1 Definitions 11--12 and §3.2's two-direction component argument
leading to Lemma 14, printed pp.13--16. The source treats finite
alphabets. We use only the common-component construction and prove
the continuous normalized test explicitly above; no finite-alphabet
compactness theorem is imported.

Ahlswede--Gacs (1976), author-hosted spreading.pdf, was opened but its
body did not parse beyond metadata. It is not recorded as a proof
read or as an additional event.
