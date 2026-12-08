# CP5 — a local erasure threshold with interacting private remainders

Status PROVED-DRAFT. This is an original-action boundary diagnostic.
It does not exclude physical transfer after all necessary Gauss, center,
boundary-source and class variables have been integrated correctly.

Let Omega be any private-link region in the four-dimensional Wilson lattice.
Fix its actual exterior R, including the labels. Let E be marked private
links such that no original plaquette contains two marked links. For each
e in E, let p_e of its six original plaquettes contain no other private
link, and write q_e=6-p_e. Thus the sum of those p_e corrected exterior
staples, B_e, is R-measurable; all other internal fields may interact without
restriction. Conditional on Omega\E, the complete field on e is

    H_e=B_e+V_e,  |V_e|<=q_e beta,  |B_e|<=p_e beta.

Every original factor remains. This is not an approximation by independent
internal staples. Only the marked links are conditionally independent,
which follows from the original-face incidence assumption.

## Arbitrary non-collinear internal fields

Write h=|B|, n=B/h, Q=q beta and suppose h>Q. Set t=h-Q. For H=B+V,
|V|<=Q, one has n dot H>=t and |H|,|H-tn|<=h+Q. Therefore

\[
 |H|-|H-tn|
 =\frac{2t(n\cdot H)-t^2}{|H|+|H-tn|}
 \ge\frac{(h-Q)^2}{2(h+Q)}.\tag{CP5.1}
\]

At h+Q=0 the domination hypothesis is impossible. This estimate is uniform
over all internal directions and correlations, unlike the simple F0(Q)/
F0(h-Q) estimate, which only contracts when h>2Q.

Let phi=log F0. DLMF10.29.1–2 and the tilted Haar integral give
A=phi'=I2/I1>=0 and A'=1-A²-3A/h. The barrier y=1-3/(2h) has
A'-y'=3/(4h²)>0 at a crossing, so A>=1-3/(2h); for h<=3/2 its
right side is nonpositive. This implies the globally valid bound
A(h)>=1-3/(1+h): trivial for h<=2, and dominated by the previous
bound for h>=1. Integrating it, for 0<=u<=v<=6beta,

\[
 \phi(v)-\phi(u)\ge v-u-3\log\frac{1+v}{1+u}
 \ge v-u-3\log(1+6\beta).\tag{CP5.2}
\]

Consequently the exact Haar moment satisfies

\[
 E[e^{-t n\cdot u_e}\mid\text{all other private links},R]
 \le (1+6\beta)^3
       \exp\left\{-\frac{(h-q\beta)^2}{2(h+q\beta)}\right\}.
 \tag{CP5.3}
\]

A value above1 is a vacuous Chernoff bound, not a probability claim.
At a good e with h>=beta(p-delta), 0<delta<2p-6 and p>=4,

\[
 E e^{-t n\cdot u_e}\le R_{\beta,p,\delta},\qquad
 R_{\beta,p,\delta}=(1+6\beta)^3e^{-\beta(2p-6-\delta)^2/12}.
\tag{CP5.4}
\]

The denominator12 uses h+qbeta<=6beta. Thus **four coherent exterior
faces already suffice**; the two remaining internal faces may be arbitrarily
coupled to the entire private region. This goes beyond CP4's five-exterior,
one-internal corridor geometry.

## Actual probability and a collective boundary bit

For the original u_e and the p exterior faces,

    p-|B_e|/beta <= sum_(exterior incident p) delta_p.

Under the original source-free E delta_p<=epsilon theorem, the expected
number of links failing h>=beta(p-delta) is at most p epsilon |E|/delta.
For constant p and delta,

\[
 P_R(\#E_{good}\ge |E|/2)\ge1-2p\epsilon/\delta.\tag{CP5.5}
\]

No independence among these good-link indicators is used. On that R event,
set the antipodal section sign

    sigma_E=sign(sum_(e in E_good) (|B_e|-q beta) n_e dot u_e).

Successively integrating the conditionally independent marked links and
then the whole interacting remainder gives, whenever R_(beta,p,delta)<1,

\[
 P(\sigma_E=-1\mid R)\le
     R_{\beta,p,\delta}^{|E|/2}.\tag{CP5.6}
\]

For two separated endpoint sets E0,E1 each of sizeM, p=4, delta=1,
ordinary union bounds give exterior mass>=1-16epsilon and endpoint-parity
signed norm squared at least (1-4R_(beta,4,1)^(M/2))_+². The same spectral
Jensen argument as CP3 bounds every signed-power mean loss by
8kR_(beta,4,1)^(M/2), once4R^(M/2)<=1. Every quantity uses its actual
conditional marginal. Source tilts need their own exterior-mass price.

## Threshold and the precise geometric consequence

At p=q=3 the retained field can be3beta n and the three internal staples
can sum to−3beta n. Then H=0, the marked link is Haar, and every such
hemisphere bit is unbiased. This local configuration is realizable at a
single original Wilson star by setting its six opposite parallel links
to the specified ±I values; all other faces still have their actual values.
It is a deterministic sharpness control for the dominance method, not a
claim that this highly frustrated completion is typical.

Thus the p>=4 result is a sufficient boundary-record obstruction. To evade
this particular **uniform domination argument**, a private design must avoid
large admissible boundary sets with four coherent exterior faces, or integrate
those records along with the physical source. Merely increasing length or
allowing two coupled internal staples does not remove it. The converse is
not proved: p<=3 does not guarantee occupation, mixing or physical contraction.

This cap-pinning mechanism is gauge covariant and independent of any
noncommutativity benefit. It diagnoses UV boundary memory. It remains distinct
from root's exact Gauss-integrated physical electric channel, whose center
sector and vacuum normalization are paid separately.
