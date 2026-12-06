# PE3 — Robust collective parity entropy on the same conditional law

**Status:** PROVED-DRAFT. Inputs LF1 and its genuine conditional product
factorization are inherited from the baseline. No effective action or physical
Wilson constant is inferred from these finite probability inequalities.

## 1. The exact collective gradient budget

For a nonempty finite layer set \(I\), define
\[
 C_I(F)=-\frac12\log\!\left(1-\prod_{j\in I}
              \tanh^2(F_j/2)\right),\qquad F\in\mathbb R^I.
\]
This is the cost of balancing the parity of those layers while retaining
their conditional distribution within each parity. Put
\(t_j=|\tanh(F_j/2)|\), \(x_j=t_j^2\), \(P=\prod_jx_j<1\).
Direct differentiation gives the formula, also valid at \(t_j=0\),
\[
 |\partial_j C_I(F)|
 =\frac{\sqrt{x_j}(1-x_j)\prod_{k\ne j}x_k}{2(1-P)}.
\]
Choose any ordering of \(I\). Since every \(x_j\in[0,1)\),
\[
 \sqrt{x_j}\prod_{k\ne j}x_k
 \le\prod_{k<j}x_k.
\]
The product telescoping identity therefore yields
\[
 \sum_{j\in I}|\partial_j C_I(F)|
 \le\frac{\sum_j(1-x_j)\prod_{k<j}x_k}{2(1-P)}
 =\frac12. \tag{PE3.1}
\]
The finite-\(F\) cost is smooth even when some \(F_j=0\), because it is a
smooth function of the product of squared hyperbolic tangents. Integration
along the line segment between \(F\) and \(\widehat F\) proves
\[
 \boxed{|C_I(F)-C_I(\widehat F)|
       \le\frac12\|F-\widehat F\|_\infty.} \tag{PE3.2}
\]
The constant is sharp already for one layer as \(F\to+\infty\), and also
in the joint large-positive-\(F\) direction for any fixed layer count.

Consequently, complete **same-skeleton, same-label, same-boundary**
residual bounds \(|F_j-\widehat F_j|\le\kappa_j\) imply
\[
 C_I(F)\le C_I(\widehat F)+\frac12\max_{j\in I}\kappa_j. \tag{PE3.3}
\]
There is no sum over layer residuals. A claim only about a few marked
plaquettes, with omitted same-condition changes, does not supply this
hypothesis.

## 2. A selectable-subset actual reference

At fixed actual LF1 skeleton \(\eta\), the original signs are independent:
\(p_\eta(s)=\prod_j(1+s_jb_j)/2\).
Select a nonempty subset \(I=I(\eta)\) **measurably from the skeleton and
its certified comparison data, not from the private signs**. Write
\(\tau_I=\prod_{j\in I}s_j\) and \(B_I=\prod_{j\in I}b_j\). Define
\[
 p_\eta^{*,I}(s)=\frac{p_\eta(s)}{1+\tau_I(s)B_I}.
\]
The \(I\)-parity is fair; its complementary signs retain their actual
conditional product law independently of that parity. Thus the total
parity is fair. The skeleton and all interior laws given \((\eta,s)\)
remain exactly the actual ones. By the same finite disintegration used
in PE1,
\[
 D(\nu^{*,I}\Vert\nu)=\mathbb E_\mu C_{I(\eta)}(F).
\]
The subset reference need not be the global minimizer; choosing all
layers gives the conditional optimum PE1. Subsets are useful when only
some layers have affordable comparison certificates.

Together with (PE3.3), selecting a minimizing subset gives the actual-law
certificate
\[
 \boxed{
 D(\nu^{*,I_*}\Vert\nu)\le
 \mathbb E_\mu\min_{\varnothing\ne I}
 \left\{C_I(\widehat F)+\frac12\max_{j\in I}\kappa_j\right\}.} \tag{PE3.4}
\]
This is an upper bound for a constructed reference, not a substitution of
the coarse approximate measure for the actual skeleton measure.

The optimization needs at most \(M\) candidates. For each distinct finite
residual level \(t\), let \(I_t=\{j:\kappa_j\le t\}\).
If \(I\) has maximum residual \(t\), then \(I\subseteq I_t\),
\(C_{I_t}(\widehat F)\le C_I(\widehat F)\), and both penalties equal \(t/2\).
Hence the minimum in (PE3.4) equals the minimum over those threshold
prefixes \(I_t\). A deterministic tie rule makes the choice measurable.
An infinite residual may be excluded; at least one finite certified layer
or an explicitly paid fallback is required.

## 3. Sharper interval certificate, retaining the full product gain

The gradient norm is a convenient additive bound, but certified intervals
give a sharper direct operation. The cost is nondecreasing in each
\(|F_j|\), so
\[
 \boxed{
 C_I(F)\le-\frac12\log\!\left[
 1-\prod_{j\in I}
 \tanh^2\!\left(\frac{|\widehat F_j|+\kappa_j}{2}\right)
 \right].} \tag{PE3.5}
\]
This is the exact maximum over the rectangle
\(\prod_j[\widehat F_j-\kappa_j,\widehat F_j+\kappa_j]\):
each extreme absolute value can be reached independently.
For (PE3.5), adding any finitely certified layer only lowers the bound.
Thus all certified layers can be used with no error sum or additive
maximum-error floor; completely uncertified layers contribute only the
neutral factor \(1\) and may be left out.

For example, if \(M\) actual certified layers satisfy
\(|\widehat F_j|+\kappa_j\le H<\infty\), then with
\(r=\tanh(H/2)<1\),
\[
 C(F)\le-\tfrac12\log(1-r^{2M}).
\]
This deterministic implication does not establish a refinement-uniform
\(H\) under the actual Wilson thermal law.

## 4. Source distillation, adverse controls, and the remaining gate

The fresh primary retrieval was Kschischang, Frey and Loeliger,
*Factor Graphs and the Sum-Product Algorithm* (IEEE TIT 47, 2001),
Section V-E, equations (21)–(23), author-hosted PDF page 14.
The exact binary parity/check-node operation is multiplication of
likelihood differences and the corresponding hyperbolic-tangent
composition of log-likelihood ratios. The page was read as an image
because text extraction omitted its formulas. The transfer here uses
that exact parity operation; no approximate loopy belief propagation,
coding threshold, or independence of the skeleton variables is imported.
The gradient inequality and subset/interval certificates above are proved
here, rather than attributed to that paper.

Adverse controls include negative biases, zero biases, unequal residuals,
a single unusable layer, and correlated skeletons. Finite checks verify
the reference on its actual conditional product law; they do not count
as a separate cycle or certify a Wilson continuum hypothesis.

For EB3 the outside expectation is still
\(\varpi_m(dA,dB)\mu_{A,B}(d\eta)\), where
\(\varpi_m=\pi_{\mathrm{therm},m}(dA)Q(A,dB)\).
Gauge-orbit averaging of endpoint prices is required if a non-equivariant
construction is used to define a physical-space bad set; it preserves
the thermal mean. Four static backgrounds remain separate unless a
genuine joint operator is supplied. Uniform actual entropy and thermal
trace bounds are still OPEN, as is the physical mass gap.
