# OM1 — original endpoint moments in a Wilson star

Date: 2026-12-07. Base: `5cf5d30cb3be4117c765938f6e792a708ee44cdf`.
Gate: `P1-COARSE-MARKED-IR-BUDGET`, original-score branch.
Status: PROVED-DRAFT; the displayed finite enclosures are EXACT-FINITE-CERTIFICATE arithmetic results under the stated geometry. No physical mass-gap claim.

## Trigger and source return

FR3 and CF1-ENDPOINT still asked for original-law moments. A bound on a fitted coarse coupling does not evaluate them. We retrieved NIST DLMF 10.25.2 and 10.32.2 (positive Bessel power series and integral), reading both displayed formulas and their domains. The operation is to integrate one original Haar variable exactly and enclose the remaining positive series by its ratio tail. No character cutoff or derivative of a substituted weight is used.

## Two precisely different finite geometries

Use normalized SU(2) Haar, identified with uniform `u in S^3`. A link in a four-dimensional cubical lattice meets six plaquettes. Its six three-link staples can be chosen independently on the open six-face star, since their internal edges are distinct. Fix four staples and the target staple to the identity and retain a sixth staple `V`, whose quaternion is `v`. Reverse only the target factor. With `s=+1,-1`, the original six-face weight is

\[
 W_s(U,V)=h(V)\exp\{\beta[(4+s)u_0+u\cdot v]\}.
\]

The dot-product convention can be obtained by replacing V by its inverse; Haar measure is unchanged. All six Wilson factors incident to U are retained. `h` is a fixed, common nonnegative retained-variable source. It is not changed with s or interpolation time. A boundary frame is fixed, and `v0` is the trace of a boundary loop closed by identity links. This is a source/conditional finite-container calculation, not a claim about the centered physical Hilbert space.

1. **Open six-face benchmark:** `h(V)=1`. This is the original Wilson action on that six-face complex with a free retained boundary link.
2. **Full two-link conditional:** choose U and V to be parallel links on opposite sides of one plaquette inside a sufficiently large ordinary 4D box. Fix every other link to I. Their union has eleven incident plaquettes. The additional five factors touching V give **`h(V)=exp(5 beta v0)`**. OM2 pays this weight explicitly. The six-face closed-form numbers below must not be reused after dropping these five exterior factors.

The sign s is a specified local plaquette insertion. It is not a coclosed magnetic twist representative. Therefore a finite certificate here does not certify global b_n, nor does it cross the physical coarse-geometry gate.

## Exact original Haar reduction

Set

\[
 f(q)=\sum_{j\ge0}\frac{q^j}{4^j j!(j+1)!},\qquad
 F(r)=f(r^2)=\frac{2I_1(r)}r,\quad
 a(r)=\frac{F'(r)}{F(r)}=\frac{I_2(r)}{I_1(r)}.
\]

Use the removable values F(0)=1 and a(0)=0. For a fixed vector A,

\[
 \int_{S^3}e^{A\cdot u}du=F(|A|),\qquad
 E_Au=a(|A|)A/|A|.
\]

For arbitrary h, retain Y=V and the interpolation `c(t)=5-2t`. The exact unnormalized coarse weight and **original** score are

\[
 z_t(v)=h(v)f(q),\quad q=\beta^2(c^2+1+2cv_0),\quad
 S_t(U,V)=-2\beta u_0,
\]

\[
 m_t(v)=E[S_t\mid V=v]
       =-4\beta^2(c+v_0)\frac{f'(q)}{f(q)}.                 \tag{OM1.1}
\]

This identity holds before making any approximation, and all twist signs in general frozen staples may instead be absorbed in their vectors. A source depending on private U would change this simple conditional Haar law and is outside OM1.1.

For h=1, integrate V first. Rotational invariance gives `int exp(beta u dot v)dv=F(beta)` for every u, so

\[
 Z_s=F(\beta)F((4+s)\beta),\qquad
 E_sX=\beta a((4+s)\beta),\quad X=\beta u_0.
\]

The inherited CF1 endpoint inequality therefore has a completely paid value:

\[
 \mathscr L_Y^2\le\mathscr L_{U,V}^2
 \le \frac\beta2[a(5\beta)-a(3\beta)].                  \tag{OM1.2}
\]

Here `L=(1/2) int_0^1 sqrt(I_t)dt`. The class masses, normalized full affinity, and common-mixture full affinity are respectively

\[
 b=\frac{F(5\beta)-F(3\beta)}{F(5\beta)+F(3\beta)},\qquad
 H_{U,V}=\frac{F(4\beta)}{\sqrt{F(3\beta)F(5\beta)}},
\]

\[
 \mathcal A_{U,V}=\frac{2F(4\beta)}{F(3\beta)+F(5\beta)}.
                                                               \tag{OM1.3}
\]

No separate normalization has discarded the class prior.

## Finite arithmetic certificate

For `f^(d)(q)`, term k is `q^k/[4^(k+d) k!(k+d+1)!]`. After term n the next-tail ratio is at most `q/[4(n+2)(n+d+3)]`. Thus the omitted positive tail is bounded by its first term divided by one minus that ratio. The checker uses n=30; all arguments in OM1 are rational. Quotient and square-root enclosures use Fraction arithmetic and integer square roots. Decimal endpoints are outward-rounded displays, not binary-floating acceptance tests.

| beta | upper half Fisher length | actual b interval |
|---|---:|---:|
| 1/2 | 0.2018979278 | [0.2120496566, 0.2120496567] |
| 1 | 0.2751517146 | [0.5738698667, 0.5738698668] |

`OM1-CHECKS.json` also certifies H and A. The length is safely below pi/2, but b is far above 1/40000. This pays a real finite original-score instance and exposes the remaining scalar problem.

## Adversarial controls and next trigger

For U(1), the identical finite-container calculation replaces F(r) by I0(r). The checker obtains b at beta=1/2 in [0.3328461879,0.3328461880] and at beta=1 in [0.6960964117,0.6960964118]. Thus integration/certification itself is not a non-Abelian mass-generation theorem.

The next obstacle is that OM1.2 uses the complete score and misses the substantial private-U refund. OM2 therefore evaluates OM1.1 under its **actual V marginal**, including the five environment factors in the eleven-face version. Ordinary regression would only give a lower bound on projected information.
