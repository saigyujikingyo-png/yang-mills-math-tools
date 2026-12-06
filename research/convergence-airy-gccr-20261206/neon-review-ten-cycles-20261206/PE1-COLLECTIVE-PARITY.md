# PE1 — Conditional collective parity reference on the actual LF1 skeleton

**Status:** PROVED-DRAFT, with exact finite controls. Baseline:
c189657eb3f7e2cd2400d4bf42d21093aaf1bb56.

This applies the generic binary KL optimum already present in ETD08 EB1
to the **conditional product law of LF1**. The new content is the explicit
same-skeleton collective construction and its gain over the prior
cheapest-single-layer reference. There is no novelty claim for the generic
binary projection, and no actual uniform physical entropy bound is asserted.

## Actual conditional construction

Fix the endpoints \(A,B\) and one of the four static backgrounds. Retain
the genuine LF1 positive skeleton marginal \(\mu_{A,B}(d\eta)\), including
every frozen temporal/non-direction-3 link and the endpoint label \(k\).
At fixed \(\eta\), the integrated private layers give
\[
 p_\eta(s)=\prod_{j=1}^M\frac{1+s_jb_j(\eta)}2,\qquad
 b_j=\frac{Z_j(0)-Z_j(1)}{Z_j(0)+Z_j(1)}
     =\tanh(F_j/2),\quad F_j=\log\frac{Z_j(0)}{Z_j(1)}.
\]
All \(Z_j\) are strictly positive. Let
\(\tau(s)=\prod_js_j\) and \(B_\eta=\prod_jb_j\). Then
\[
 p_\eta(\tau=t)=\frac{1+tB_\eta}{2}.
\]
Define the actual conditional reference
\[
 \boxed{p_\eta^*(s)=\frac{p_\eta(s)}{1+\tau(s)B_\eta}.} \tag{PE1.1}
\]
It is normalized, gives each total parity mass \(1/2\), and retains exactly
the original conditional law \(p_\eta(s\mid\tau)\).
Also retain the original interior law given \((\eta,s)\) and the original
skeleton marginal \(\mu_{A,B}\).
The new signs are generally correlated. They must not be represented as
independent fair spins.

## Exact minimum and collective gain

For any other conditional reference \(q_\eta\) giving each parity mass
\(1/2\), the KL chain rule yields
\[
\begin{aligned}
 D(q_\eta\Vert p_\eta)
 &=D(\mathrm{Unif}\Vert p_{\eta,\tau})
   +\frac12\sum_{t=\pm1}
       D(q_\eta(\cdot\mid\tau=t)\Vert p_\eta(\cdot\mid\tau=t))\\
 &=C_M(b)+D(q_\eta\Vert p_\eta^*),\\
 C_M(b)&=-\frac12\log\left(1-\prod_jb_j^2\right).
\end{aligned} \tag{PE1.2}
\]
Thus \(p_\eta^*\) uniquely minimizes the conditional problem. By
disintegration over the unchanged actual skeleton and unchanged actual
interiors,
\[
 \boxed{D(\nu_{A,B}^*\Vert\nu_{A,B})
   =\mathbb E_{\mu_{A,B}}
       \left[-\frac12\log\left(1-\prod_jb_j^2\right)\right].} \tag{PE1.3}
\]
Both sides may take the extended value \(+\infty\). Passing allocations
to canonical parity by the LF1 endpoint center-gauge map can only
decrease relative entropy.

Since \(\prod_jb_j^2\le b_i^2\) for every \(i\),
\[
 C_M(b)\le \min_i\log\cosh(F_i/2). \tag{PE1.4}
\]
The gain is strict if \(M\ge2\) and all biases are nonzero with
\(|b_j|<1\). For equal biases \(b_j=r\),
\[
 C_M=-\frac12\log(1-r^{2M})
 \le\frac{r^{2M}}{2(1-r^{2M})}. \tag{PE1.5}
\]
At \(r=1/2\), the cheapest-layer price remains the constant
\(-\frac12\log(3/4)>1/10\). Eight layers give instead
\(C_8\le1/131070<10^{-5}\). This deterministic comparison does not
establish such actual Wilson biases.

## What remains paid

The optimization fixes the actual skeleton and requires parity balance
conditionally on it. It is not a uniqueness statement among all
globally-balanced references that may reweight the skeleton.

The distinction is substantive. Let two equally weighted skeletons have
\(B_\eta=+r\) and \(B_\eta=-r\), with \(0<r<1\). The actual law already
has globally balanced parity and hence requires zero global reference
cost, while (PE1.3) pays \(-\frac12\log(1-r^2)\), diverging as \(r\uparrow1\).
Thus this construction captures product suppression at fixed skeleton;
it does not exploit cancellation between opposite skeleton parity biases.


For the downstream EB3 gate, the outside law is still the actual thermal
row
\[
 \varpi_m(dA,dB)=\pi_{\mathrm{therm},m}(dA)\,Q(A,dB),
\]
and therefore the required price is
\(\mathbb E_{\varpi_m}\mathbb E_{\mu_{A,B}} C_M\).
The ordinary stationary pair, a reflected two-block law, a bare Wilson
histogram, or independent layer marginals cannot replace it.
Each static background is treated separately unless a genuine joint
operator is constructed. PE2 attacks the still-unpaid lower tail of this
actual collective price.

## Actual source event

The obstacle was the loss of the product gain in the existing
cheapest-layer construction. After recording that obstacle, the primary
retrieval read Csiszár–Shields, *Information Theory and Statistics:
A Tutorial* (2004), Section 3, Theorem 3.2 and its proof,
[author-hosted PDF](https://www.renyi.hu/~csiszar/Publications/Information_Theory_and_Statistics:_A_Tutorial.pdf).
Its positive finite linear-family projection/Pythagorean mechanism
guided the conditional construction. Its logarithm convention differs
by a constant; every formula here uses natural logarithms. The complete
finite derivation above supplies the actual adapter, rather than
importing any physical inference from the source.
