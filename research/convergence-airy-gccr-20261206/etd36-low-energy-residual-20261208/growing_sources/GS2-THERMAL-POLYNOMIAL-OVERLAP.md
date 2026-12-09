# GS2 — Degree-explicit overlap of complete Wilson conditional rows

Status: **PROVED-DRAFT**. This is an actual-law estimate, uniform over all
complex source coefficients. Constants are deliberately conservative.

Use JR3's actual eleven-face law

\[
 dp\propto e^{\beta(u\cdot v+A\cdot u+B\cdot v)}du\,dv,
 \qquad4\le|A|,|B|\le5,
\]

and any nonzero amplitude F of degree at most L separately in u and v.
Every conditional below is normalized under its own actual squared source
section; no reference source normalizer is substituted. Put D=L+1.
Let (u*,v*) be the unique action maximum, and V(u)=beta|u-u*|².
For beta>=256D and two legal rows u,u' with V(u),V(u')<=32D,

\[
 \boxed{\int\min\{dp^F(v\mid u),dp^F(v\mid u')\}
 \ge\kappa_L:=\frac3{64}e^{-1200D}48^{-4L}
 \ge e^{-1220D}.}                                      \tag{1}
\]

The integral of a minimum means overlap relative to any common dominating
measure. This is a pairwise overlap; a common pointwise minorizing density
for all polynomial sections is not asserted.

## 1. Place most of every normalized row in a common cap

The inherited MC1 polynomial-vMF energy budget, already proved on the
original continuous sphere, gives

\[
 E^P_H|v-\widehat H|^2\le\frac{2(4L+3)}{|H|},
 \quad H=\beta(B+u),\quad3\beta\le|H|\le6\beta.          \tag{2}
\]

This inherited input earns no new event. The best-response map
u->widehat(B+u) is 1/3-Lipschitz: the identity
|rn-sm|²=(r-s)²+rs|n-m|² and r,s>=3 prove it directly.
Therefore, for Vv=beta|v-v*|²,

\[
 E[V_v\mid u]\le\tfrac{16}{3}D+\tfrac29V(u)
 \le\tfrac{112}{9}D.                                  \tag{3}
\]

Markov's inequality puts at least29/36>3/4 of each row in
Vv<=64D. This remains true when F has zeros; identically zero sections
have zero marginal mass and are excluded from the state space.

## 2. Clear the spherical denominators exactly

Use stereographic coordinates centered at v* (rotate v*=e0), with

\[
 v_0=\frac{1-|z|^2/\beta}{1+|z|^2/\beta},\qquad
 v_\perp=\frac{2z/\sqrt\beta}{1+|z|^2/\beta}.
\]

The Euclidean ball C={|z|²<=32D} contains Vv<=64D because
|v-v*|²=4|z|²/(beta+|z|²) and beta>=256D. Its radius in the
original sphere is small, with |z|²/beta<=1/8. Every restricted
degree-L polynomial P(v) becomes exactly

\[
 P(v(z))=Q(z)/(1+|z|^2/\beta)^L,\qquad\deg Q\le2L.
\]

Its original Haar-vMF squared tilt on C is proportional to

\[
 |Q(z)|^2w_H(z)dz,\qquad
 w_H=e^{H\cdot v(z)}(1+|z|^2/\beta)^{-(2L+3)}.           \tag{4}
\]

All factors independent of z have been omitted only inside this
conditional normalization. Since |widehat H-v*|<=sqrt(32D/beta)/3,
|H_perp|<=2sqrt(32 beta D), and |H|<=6beta, on C

\[
 |H\cdot(v(z)-v*)|\le12|z|^2+
 4\sqrt{32D}|z|\le512D.
\]

The logarithmic oscillation of the second factor in (4) is at most
(2L+3)log(9/8)<=D. Thus

\[
 \sup_Cw_H/\inf_Cw_H\le e^{1025D}\le e^{1200D}.          \tag{5}
\]

## 3. Remez turns polynomial zeros into a paid overlap

For normalized Lebesgue measure sigma on a three-dimensional ball,
the Brudnyi–Ganzburg inequality implies for degree d real polynomials
and measurable E subset C,

\[
 \sup_C|P|\le (12/\sigma(E))^d\sup_E|P|.                 \tag{6}
\]

Normalize a complex Q by ||Q||L2(sigma)=1. One real component has
L2 norm at least1/sqrt2. Applying (6) to that component shows

\[
 \sigma\{|Q|<(2\sqrt2\,48^{2L})^{-1}\}<1/4.
\]

Otherwise its supremum would be at most1/(2sqrt2), contradicting
its L2 norm. For two rows these good sets intersect in measure at
least1/2. By (5), each normalized cap density is at least
e^(-1200D)/(8*48^(4L)) there. Multiply by cap mass3/4 and
intersection measure1/2 to get (1). The same argument applies to
complex coefficients and coefficients varying arbitrarily with beta
or the frozen exterior. No independence of the exterior is used.

## Primary proof inspected

Yu. A. Brudnyi and M. I. Ganzburg, *On an extremal problem for
polynomials in n variables*, Math. USSR Izv.7 (1973),345–356.
Read the complete section3 proof (printed pp.350–353): the one-dimensional
extremal reduction, ray localization lemmas, Theorem2 and convex-body
extension. Original English PDF gateway:
https://www.mathnet.ru/php/getFT.phtml?jrnid=im&option_lang=eng&paperid=2251&what=fullteng .
The convenient constant (4n/lambda)^d is also explicitly verified in
Alexander Brudnyi, arXiv:math/9908105, first-page equations(1.1)–(1.2):
https://arxiv.org/pdf/math/9908105 .

The thermal cap, exact denominator clearing, weighted normalized overlap
and explicit constants above are the new Wilson-law return. They are not
a claim that the unweighted Remez paper establishes Gibbs mixing.
