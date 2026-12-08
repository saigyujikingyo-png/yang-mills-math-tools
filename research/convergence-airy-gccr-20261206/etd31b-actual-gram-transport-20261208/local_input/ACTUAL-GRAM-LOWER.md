# Actual isotropic Gram response has a paid angular ultraviolet lower bound

Date: 2026-12-08. PROVED-DRAFT; continuous finite Wilson measure. This theorem
concerns the local normalized response R, not its signed cumulant.

## Obstacle and reattack

Exact radial cancellation in ETD27/29 removed the common F0(2beta+4lambda)
factor. It did not prove that an absolute sum of the remaining nonnegative
responses tends to zero. The new local noncommutation theorem also does not
measure a center-odd channel. We therefore return to the actual single-star
geometry, using the first moment of its four neighboring conditional Haar laws.
This gives a direct actual-law lower bound on the remaining Gram response.

## Theorem and proof

Fix a central link e in direction d and choose two different transverse
directions mu,nu. The four tunable plaquettes have staples v1,...,v4 at
the positive/negative mu and nu faces. The other two staples have coupling beta.
At the isotropic endpoint all six couplings equal beta. Set

\[
 A(h)=I_2(h)/I_1(h),\quad a_*=A(6\beta),\quad
 D_T=\sum_{1\le i<j\le4}(1-v_i\cdot v_j),\quad V_T=\sum_{i=1}^4v_i.
\]

The exact ETD27 response is
`R=4A(6beta)-A(h) Hhat dot V_T`, where `h<=6beta`.
The derivative `A'(h)` is the variance of the tilted Haar coordinate, hence
nonnegative. Consequently

\[
 R\ge a_*(4-|V_T|)
 =a_*\frac{2D_T}{4+|V_T|}\ge\frac{a_*}{4}D_T.
 \tag{1}
\]

This argument also covers negative `Hhat dot V_T`; no sign is lost there.
At `h=0` the term with Hhat is interpreted as zero. The retained upper bound
is `0<=R<=8`.

For each of the four transverse faces, select its link parallel and opposite
to e, at x+hatmu, x-hatmu, x+hatnu or x-hatnu. On lattice sides >=4 these four
private links are distinct and no original Wilson plaquette contains two of
them. Each staple contains exactly one of these links. Freeze the central link
and every other link, as well as the twist label. With any nonnegative source
avoiding these four links, the four staples are genuinely conditionally
independent vMF variables on S3, with respective concentrations h_i<=6beta.
Their first moments have norm A(h_i)<=a_*. Hence

\[
 \mathbb E(D_T\mid\mathrm{ext})
 =\sum_{i<j}(1-\mathbb Ev_i\cdot\mathbb Ev_j)
 \ge6(1-a_*^2).
\]

Combining this with (1) proves

\[
 \boxed{\mathbb E(R_e\mid\mathrm{ext})\ge
 m_\beta:=\tfrac32 A(6\beta)[1-A(6\beta)^2].}
 \tag{2}
\]

R_e does not depend on the central link. Integrating that link first, as in
ETD27, or last gives the same expectation under its actual marginal. Thus (2)
is an actual-law bound for the same R_e function, not a reference or
independent-staple surrogate. The independence was used only after conditioning on a legal set
of four private links. The marginal external law is unrestricted.

Since `0<=R<=8`, `E R^2<=8 E R`. Cauchy-Schwarz/Paley-Zygmund then gives

\[
 \mathbb P(R_e\ge m_\beta/2\mid\mathrm{ext})\ge m_\beta/32.
 \tag{3}
\]

Select central links on a spacing-four grid, with a common direction and the
same two transverse directions. Their four-link private sets share no Wilson
plaquette, and the observed star staples contain no other set's private link.
Conditioning on their common complement yields independent events (3).
For n selected stars, the exponential-moment argument used in
LOCAL-NONCOMMUTATION therefore gives

\[
 \mathbb P\!\left(\#\{e:R_e\ge m_\beta/2\}<nm_\beta/64\right)
 \le\exp[-nm_\beta/256],\qquad
 \mathbb E\sum_eR_e\ge nm_\beta.
 \tag{4}
\]

The four-link private sets in this proof are a new conditional device; they
are not being substituted for ETD27's central integrated checkerboard links.
They establish the distribution of the same R_e function under the original
law and its exact marginal. One may restrict the selected stars to a valid
thin-band interior; the same estimates hold with its actual selected n.
Sources must avoid the new private links for this occupation statement.
To identify this same R_e with the response obtained by differentiating a
source-weighted ETD27 integrated kernel, the source must ALSO avoid the central
integrated link and have no extra dependence on the differentiated coupling.
Otherwise the occupation theorem for R_e remains valid, but the source-weighted
central integral need not be F0(h_e), so its response is a different quantity.
The usual fixed sources outside both seams satisfy the intersection of these
support requirements when all selected private links lie within the seams.

Fixed-order Bessel asymptotics give
`A(6beta)=1-1/(4beta)+O(beta^{-2})`, so

\[
 m_\beta=\frac{3}{4\beta}+O(\beta^{-2}).
 \tag{5}
\]

Together with ETD27's source-free isotropic upper mean estimate, this brackets
the local response between a paid `Omega(beta^{-1})` and the inherited
`O(log(beta)/beta)`. The upper estimate is not needed anywhere in this proof.

## A further return: fixed occupation probability from log-concave projections

The probability m_beta/32 in (3) shrinks with beta. A lower mean and the crude
bound R<=8 therefore still allow sparse large responses. We addressed this
new obstacle by reading the log-concave density / increasing hazard / survival
function implication (An, Proposition 1) and returning to the continuous S3
projection law. This yields a fixed probability, not merely a better numerical
constant in (3).

For arbitrary H and fixed v in S3, let `t=u dot v`, `q=H dot v`, and
`k=|H-qv|`. Conditional integration over the perpendicular S2 shows that t
has density, up to its positive normalizer,

\[
 f(t)=e^{qt}\frac{\sinh(k\sqrt{1-t^2})}{k},\quad -1<t<1.
 \tag{6}
\]

At k=0 the quotient is `sqrt(1-t^2)`. The function `log sinh z` is increasing
and concave for z>0; `sqrt(1-t^2)` is concave. Thus f is log-concave for every
H, without any bound on h. For `0<c<=1`, `Z=1-c t` has a nonnegative
log-concave density; c=0 gives the constant one.

Here is the needed moment consequence, with its assumptions proved rather
than treating the S3 law itself as a Euclidean log-concave measure. If Z>=0 has
a log-concave density f, then for fixed s>=0 the ratio `f(x+s)/f(x)` decreases
with x. Consequently `P(Z>x)/f(x)` decreases and the hazard increases.
For the survival function F(x)=P(Z>x), this gives
`F(x+y)<=F(x)F(y)` for x,y>=0. The survival function is one below the lower
endpoint of the support and zero above its upper endpoint; only the latter
is a zero extension.
Equivalently, log F is concave and log F(0)=0. Integrating the inequality yields

\[
 \tfrac12\mathbb EZ^2
 =\int_0^\infty\!\int_0^\infty F(x+y)dxdy
 \le\left(\int_0^\infty F(x)dx\right)^2
 =(\mathbb EZ)^2.
 \tag{7}
\]

For independent vMF v_i,v_j, apply (7) first conditionally on v_i, then to
`v_i -> 1-v_i dot E v_j`. The latter is of the allowed affine form since
`|E v_j|<=1`. This proves

\[
 \mathbb E(1-v_i\cdot v_j)^2
 \le4[\mathbb E(1-v_i\cdot v_j)]^2.
\]

Minkowski in L2, without independence of the six pair deficits, now gives
`E D_T^2 <=4(E D_T)^2`. Paley-Zygmund at 1/2 and the already-paid mean yield

\[
 \boxed{\mathbb P(R_e\ge m_\beta/2\mid\mathrm{ext})\ge1/16.}
 \tag{8}
\]

The SAME four-private-link geometry then strengthens the occupation conclusion
to

\[
 \boxed{\mathbb P\!\left(\#\{e:R_e\ge m_\beta/2\}<n/32\right)
 \le e^{-n/128}.}
 \tag{9}
\]

The earlier weaker derivation is retained to make the obstacle and return
auditable. Formula (9) is the final local response occupation bound. It is
uniform in all exterior staple centers and in beta, with the response threshold
shrinking as `3/(8 beta)`. It does not identify a thin-band row loss with a
single star response.

## Consequence and precise limit

If the number of these stars grows faster than beta, their unnormalized sum
of mean responses cannot be small. Radial cancellation leaves angular thermal
response. This rules out the particular attempt to obtain a small signed
response merely by making the absolute first-moment sum tend to zero.

It says nothing adverse about the centered signed cumulant
`kappa(s,R_X,R_Y)`, which removes disconnected means. It also gives no lower
bound on the physical class bias, and no contradiction to a mass gap.
The same-source signed cancellation or an actual parity-sensitive transport
estimate is still required. Nothing here is extended uniformly to the whole
two-parameter defect interpolation region.

## Sources and provenance

The exact R formula and nonnegative upper bound are inherited from ETD27 and
ETD29 ALGEBRA. NIST [DLMF 10.29](https://dlmf.nist.gov/10.29),
[10.32.2](https://dlmf.nist.gov/10.32.E2), and
[10.40.1](https://dlmf.nist.gov/10.40.E1) provide the scalar Haar/Bessel formulas
and the fixed-order asymptotics. The variance proof of monotonicity, geometry,
conditional occupation and actual-law lower bound above are self-contained
deductions, not claims that these references prove Wilson dynamics.

Mark Yuying An, *Log-concave Probability Distributions: Theory and Statistical
Testing*, November 1995 working paper,
[primary manuscript](https://econwpa.ub.uni-muenchen.de/econ-wp/game/papers/9611/9611002.pdf),
Lemma 1 and Proposition 1 (printed pages 4-7), was read for the survival/hazard
implication. The S3 marginal calculation, its application to two independent
conditional Wilson staples, and the response occupation (8)-(9) are deductions
in this packet. The generic log-concavity implication is not claimed as new.
