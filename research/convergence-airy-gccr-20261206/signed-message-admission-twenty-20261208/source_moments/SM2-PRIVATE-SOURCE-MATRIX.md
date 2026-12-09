# SM2 — exact private-product moments and the actual outer source matrix

Status: PROVED-DRAFT. The source may couple every private variable; only
the conditional Wilson law, not the source, is required to factor.

## Trigger and source

SM1 cannot be iterated as APO20's Haar-coercivity argument: the next
conditional second moment raised to p is not a fixed squared polynomial
and may depend on all other link fields. An unconditional product-space
hypercontractive theorem is inapplicable to the full Wilson measure.

Read Mossel–O'Donnell–Oleszkiewicz, arXiv:math/0503503v2,
https://arxiv.org/pdf/math/0503503 , Section3.2 Proposition3.11 and the full
AppendixA proof (printed pages33–34). The usable mechanism is the mixed
norm/Minkowski swap for genuinely independent coordinates. Independence
is supplied here only by a proved private-link geometry.

## Conditional theorem

Let z retain all twist labels and all nonprivate links. Suppose every
original plaquette contains at most one private link e in P. Then the
original conditional law is exactly product_e p_(H_e(z)).
For any joint polynomial F(z,u), degree at most L_e in each u_e,

\[
 E[|F|^{2p}\mid z]\le K_P\big(E[|F|^2\mid z]\big)^p,
 \qquad K_P=\prod_{e\in P}K_{L_e,p}. \tag{SM2.1}
\]

All cross terms in F remain. Coefficients may be arbitrary measurable
functions of z. For two variables, first apply SM1 at each y to the x
polynomial, then apply its Hilbert-valued version to the y polynomial
with target L2(p_x). The result is the product of the two norm constants.
Induction proves (SM2.1). Equivalently use the AppendixA mixed norm proof.
No integrated interacting marginal is called a single-link heatbath.

For a measurable event E and e(z)=P(E|z), conditional Holder gives

\[
 E[|F|^2 1_E\mid z]\le K_P^{1/p}
       e(z)^{1-1/p}E[|F|^2\mid z]. \tag{SM2.2}
\]

## Complete finite-source matrix, with the outer law unchanged

Let Phi(z,u) be a finite vector of such sources, let
G(z)=E[Phi Phi*|z], B=E G, and restrict B to its positive range.
Define

\[
 \Theta_E=
 B^{-1/2}E[e(z)^{1-1/p}G(z)]B^{-1/2}.
\]

Then, as quadratic forms on the entire source span,

\[
 B^{-1/2}E[1_E\Phi\Phi^*]B^{-1/2}
 \preceq K_P^{1/p}\Theta_E. \tag{SM2.3}
\]

For every coefficient c, (SM2.2) applies to c*Phi; integrate in the
ORIGINAL z marginal. This proves the Loewner statement including all
interference. Null sources vanish almost surely and are removed.

The new coefficient K_P has no beta dependence for fixed private degrees.
The price can grow with the number of private source variables. A uniform
conditional event bound e(z)<=epsilon gives the scalar consequence
K_P^(1/p)epsilon^(1-1/p); an averaged bound E e<=epsilon alone does not.
The actual matrix Theta_E is still required in the latter case.

This explicitly identifies the remaining outer source budget. It does not
pretend to prove that budget, and does not supplant ETD33's separate all-L2
message completion. The method is legal for ETD27 checkerboards once their
no-shared-plaquette condition is imposed, and for any smaller private set.

## Next obstruction

Hiding the class label, or averaging unrelated staple fields, can make the
source norm very different across conditional components. SM1's uniform
constant and SM2's exact factorization do not themselves control this
mixture. SM3 tests that obstruction inside an original Wilson conditional.
