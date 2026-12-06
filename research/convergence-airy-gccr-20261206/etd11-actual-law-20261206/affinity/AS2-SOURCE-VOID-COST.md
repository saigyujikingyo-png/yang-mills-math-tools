# AS2 — Positive endpoint sources cannot make a global raw-cocycle reference affordable

Base 77edb4232bcd94bec19a7022147ae99233cd4fc2; 2026-12-06.
Status PROVED-DRAFT, conditional only on the inherited ETD10-R11 MON estimate stated below. This cycle does not claim to independently reprove MON.

## Attempt, obstruction, retrieval, return

After AS1, the attempted repair was to keep a global cocycle/no-raw-monopole reference, but weight it by the actual positive endpoint source used by a near-survivor. The obstruction recorded before retrieval was that an endpoint tilt leaves the free private-link conditionals unchanged. The primary reading was Csiszar, I-Divergence Geometry of Probability Distributions and Minimization Problems, Annals of Probability 3 (1975), pp.146–148, especially the I-projection definition and conditional-density geometry. Source URL https://web.mit.edu/6.291/www/handouts/csiszar_Idiv.pdf; inspected page screenshots, not an unread citation. The conclusion below is proved directly; the source supplies the mechanism, not a lattice theorem.

## Frozen original law and the inherited finite-energy input

Let nu be the original positive finite Wilson path/bridge law, including the actual frozen endpoints and all static/twist labels. Select M pairwise link-disjoint elementary interior 3-cubes, with their selected two private links free. Each previously exposed selected cube charge is measurable outside the next selected pair. Let G denote absence of the naked plaquette-sign monopole on every selected cube. The event that the full naked sign 2-cochain is closed is contained in G.

ETD10-R11 gives, for beta>=1 and every fixed exterior and labels,

  Pr(M_c=1 | exterior of the selected pair) >= p_beta,
  p_beta=C0 beta^(-6) exp(-6 beta),
  C0=exp(-27/80)/(18432 pi^2 10^6).

All statements below also hold with any established bound p_beta=c0 beta^(-k) exp(-c beta); no new unreviewed improvement of c is used here.

Let H>=0 be any exterior/endpoint-measurable weight, independent of the selected private links, with 0<E_nu H<infinity. Define the ACTUAL normalized source law

  nu_H(dU)=H(U)nu(dU)/E_nu H.

H may be arbitrarily large and may vanish. No L-infinity source bound is assumed. Examples include positive endpoint Perron factors, |f(A)|^2, and |f(A)g(B)| when integrable. A signed source is not itself a probability density; apply this statement only to its genuine nonnegative envelope. An H depending on selected private variables is outside this theorem.

## Source-uniform no-void bound

The conditional Radon–Nikodym factor H is constant on each selected private pair fiber. It therefore cancels from its conditional normalization. The MON lower bound holds under nu_H for nu_H-almost every exterior. Sequential conditioning, without independent charges, gives

  nu_H(G) <= (1-p_beta)^M <= exp(-M p_beta).          (AS2.1)

The same result holds under any mixture of the retained labels because the bound is uniform in them. This is the original Wilson law after a legitimate source tilt, not a Haar surrogate or a separately sampled background.

## Cost of a nearly supported reference

Write E=M p_beta. Let rho be any proposed reference probability, and suppose rho(G)>=1-delta, 0<=delta<=1. If rho is not absolutely continuous with respect to nu_H, its relative entropy is infinite. Otherwise put r=rho(G), t=nu_H(G). The entropy chain rule for the partition {G,G^c} gives

  D(rho||nu_H) >= r log(r/t)+(1-r)log((1-r)/(1-t))
                >= r log(1/t)-h(r)
                >= (1-delta)E-log2.                 (AS2.2)

Here h(r)=-r log r-(1-r)log(1-r). The first step follows by conditional Jensen on each of the two sets. In the special case rho(G)=1, the exact decomposition is

  D(rho||nu_H)=D(rho||nu_H(.|G))-log t >=-log t>=E.  (AS2.3)

Equality in the first lower bound is achieved precisely by the conditioned actual law when t>0. This is a minimization of the reference cost, not merely a bound for a chosen construction.

The same partition and Cauchy–Schwarz give a direct loss of overlap:

  Aff(rho,nu_H)<=sqrt(rt)+sqrt((1-r)(1-t))
               <=exp(-E/2)+sqrt(delta),              (AS2.4)
  TV(rho,nu_H)>=1-delta-exp(-E).

Thus even a reference permitted a small bad mass cannot be substituted without a large actual-law price.

## Physical-refinement implication and precise boundary

For a fixed positive physical free-interior volume, the selected cube count satisfies M>=c_geom a^(-4). Along the stipulated logarithmic tuning

  beta(a)=(11/(3 pi^2)+o(1))log(1/a),
  M p_beta >= a^(-(4-22/pi^2)+o(1)) -> infinity.

For the generic c-beta bound the criterion is limsup beta/log(1/a)<4/c. This interface can accept a future independently reviewed improvement to the local exponent without changing the source argument.

Consequently any reference supported on globally closed naked plaquette signs has divergent KL cost against every such positive endpoint source law. Near survival of an endpoint source cannot defeat this result because no information about survival was used: its measurable location alone is sufficient.

This does NOT prohibit local deletion/repair, density-good events, conditional sources that depend on the private interiors, or physical coarse topology. Naked signs are microscopic defects. No confinement or mass-gap conclusion follows. The next viable attempt is an actual source-uniform law allowing a diverging number of sparse defects.

## Evidence and sources

- Inherited MON source: repository ETD10-MARKED-UV-RESPONSE.md R11, unchanged coefficient 6. The independent MON audit belongs to the separate defect line, not this cycle.
- Primary retrieval: https://web.mit.edu/6.291/www/handouts/csiszar_Idiv.pdf, pp.146–148, tool refs turn616625564view0 and screenshots turn610744831view0/1. Source use limited to I-projection/conditional entropy method; all inequalities above proved here.
- Exact finite checks of source cancellation, sequential bounds and conditioned-law density are in the accompanying checker. They do not numerically certify the exponentially small Wilson probability.
