# NR10 — From a cheap classical monopole to an actual probability statement

Date 2026-12-06. Baseline c189657eb3f7e2cd2400d4bf42d21093aaf1bb56.
Gate: actual common-measure input to P1-MARKED-ENTROPY-LEDGER.
Status: PROVED-DRAFT with exact finite incidence/rational controls; the
continuous-refinement monopole-density claim remains OPEN.

## Trigger and retrieved mechanism

Neon ETD06B N1 reports a classical local action at most 2.2261 and uses a
one-loop activity plus sparse Poisson model to conclude that the event
G of no sign monopoles vanishes at fixed physical volume, and that a
global unweighted decoder fails. The initial attempted inference stops
at two different unpaid steps: a fixed-background classical infimum is
not a dimension-uniform conditional activity, and a diverging first
moment does not determine a void probability.

After recording NR10-TRIGGER.json, we retrieved Liggett–Steif,
*Stochastic domination: the contact process, Ising models and FKG
measures*, arXiv:math/0504530, Theorem 1.2, its proof in Section 4,
Section 2's sequential-coupling argument and the exchangeable-mixture
discussion after Theorem 1.3. The transplanted operation is to keep
actual conditional probabilities along the exposure order. We do NOT
import the contact-process theorem, downward FKG, or independent defects
into the Wilson law.

The source for Neon's quoted 0.2156(4) density was also read:
Alexandru–Haymaker, arXiv:hep-lat/0009013, pages 1 and 3. Its authors are
not Kovacs–Tomboulis; it uses their formulation and reports the quoted
density at beta=2.3. The paper explicitly says its statistics do not
support a scaling analysis.

## NR10.1 — An exact feasible four-link trial

Use a periodic four-dimensional lattice with every period at least three.
Action is S=beta sum_p(1-w_p), w_p=ReTr(U_p)/2. Select one plaquette p.
Set its four oriented boundary links to exp(i theta sigma3), using inverse
values on the two oppositely traversed positive links; all other links
are the identity.

Exactly 21 plaquettes change: p has w_p=cos(4 theta), and the other 20
have trace cos(theta). For pi/8<theta<pi/2 sufficiently close to pi/8,
only p is negative. Exactly four incident three-cubes carry odd sign
monopole charge; in the dual complex these form the elementary closed
loop. Thus the infimum in this defect class satisfies

$$
\inf_{\text{this monopole class}}\frac{S}{\beta}
\le 1+20(1-\cos(\pi/8)).
\tag{NR1}
$$

The right side is approximately 2.5224093498. The limiting plaquette
has zero trace; the negative-sign event is open, so NR1 is an infimum
statement, not a claim that its boundary point is a negative plaquette.

There is also a completely rational feasible configuration. Set

$$
t=\frac{1989123674}{10^{10}},\qquad
q=\left(\frac{1-t^2}{1+t^2},0,0,\frac{2t}{1+t^2}\right).
$$

The exact rational trace of q^4 is strictly negative, and its action
obeys

$$
\frac{S(q)}{\beta}<\frac{2522410}{10^6}=2.522410.
\tag{NR2}
$$

No floating trigonometry enters this acceptance check. Actual periodic
face/cube incidence is checked on 3^4, 4^4 and 6^4.
This recovers a cheap classical trial. It does not certify the reported
L-BFGS number 2.2261, its optimality, or an activity lower bound.

## NR10.2 — A genuine conditional Wilson defect bound

Let c be a free elementary spatial three-cube; its twelve positive links
are variable, not fixed bridge endpoints. The remaining links and any
static twist labels are conditioned on. In d=4 exactly 54 plaquettes
touch these twelve links, for periods at least three. For either sign
of each twist weight, the conditional exponent beta sum s_p w_p has
oscillation at most 108 beta. Therefore, with respect to product Haar,

$$
\mu(dU_c\mid U_{c^c},\text{labels})
\ge e^{-108\beta}\,dU_c.
\tag{NR3}
$$

Plant the four-link pattern above inside one face of c, now using the
robust rational quaternion q=(4/5,0,0,3/5). Its six cube-face traces are

$$
-\frac{527}{625},\quad
\frac45,\ \frac45,\ \frac45,\ \frac45,\quad 1.
$$

Move each of the twelve links inside a geodesic S^3 ball of radius
r=1/16 about the target. Product telescoping and bi-invariance give a
plaquette trace change at most 4r=1/4, so every sign above persists.
The normalized Haar mass v(r) of this ball satisfies

$$
v(r)=\frac2\pi\int_0^r\sin^2 t\,dt
\ge\frac{r^3}{24}=\frac1{98304}.
$$

For this elementary lower bound use sin(t)>=t/2 on [0,1] and pi<4.
Combining with NR3 proves the actual conditional estimate

$$
\boxed{
\mu(M_c=1\mid U_{c^c},\text{labels})
\ge p_\beta:=98304^{-12}e^{-108\beta}>0.}
\tag{NR4}
$$

It remains valid under positive mixtures of Wilson twists, or restored
positive Wilson bridge measures when all twelve links are free internal
links: after conditioning the exterior, the mixture is of conditional
laws with the same lower bound. It does not apply without modification
to arbitrary coarse actions or to a hard event-conditioned law.

This construction is local and deliberately conservative. Its role is
to demonstrate the exact kind of actual conditional estimate needed,
not to claim an efficient continuum exponent.

## NR10.3 — No independence or Poisson approximation is needed for avoidance

Choose M cubes with pairwise disjoint twelve-link sets. On a periodic
N0×N1×N2×N3 torus one possible family has

$$
M=N_0\prod_{i=1}^{3}\lfloor N_i/2\rfloor.
$$

Previously observed cube-charge events are measurable outside the next
cube's links. The tower property therefore preserves NR4 even after
conditioning that all previous cubes are uncharged. Sequential exposure
gives

$$
\boxed{\mu(G)\le(1-p_\beta)^M\le e^{-Mp_\beta}.}
\tag{NR5}
$$

This is a fixed-beta volume bound in the actual Wilson law. It uses no
FKG, no independent cube charges and no Poisson assumption. At every
finite beta and finite torus, mu(G)>0 as well: a sufficiently small open
neighborhood of all identity links has every trace positive, and the
Wilson density is strictly positive there. Thus a sampled frequency
zero is not the exact value of mu(G).

Under the one-loop scaling stipulated in Neon's argument,

$$
\beta(a)=\frac{11}{3\pi^2}\log(1/a\Lambda)+o(\log(1/a)),
\qquad M\asymp a^{-4},
$$

the exponent furnished by NR4 satisfies

$$
Mp_{\beta(a)}
=\exp\left[
\left(\frac{12\pi^2}{11}-108+o(1)\right)\beta(a)+O(1)
\right]\longrightarrow0.
\tag{NR6}
$$

Hence NR5 becomes uninformative in that limit. It does NOT prove that
G survives; it shows exactly why the actual uniform input proved here
does not establish Neon's claimed collapse. A conditional activity with
a sufficiently small exponent, or a different rigorous void estimate,
is still required. The classical infimum NR1 alone does not supply it.

## NR10.4 — Why the first moment and a sampled zero cannot close the gap

For each n, draw W with equal probabilities from {n^(-2),1/2}; conditional
on W, draw n independent defect indicators. The unconditional law has
full support, is exchangeable and positively associated. It satisfies

$$
\mathbb E N=\frac n4+\frac1{2n}\longrightarrow\infty,
\qquad
\Pr(N=0)=\tfrac12(1-n^{-2})^n+2^{-(n+1)}
\longrightarrow\frac12.
\tag{NR7}
$$

Positive association follows by conditioning on W: the conditional product law is associated, and the conditional expectations of increasing functions are increasing in W, so their additional covariance is nonnegative.

This is a finite countercontrol to a probability inference, not a Wilson
counterexample. A large expected unweighted decoding error similarly
does not prove that the decoding sufficient event has probability zero.
The real problem is its distribution and source-weighted conditioning.

If thirty observations were genuinely independent, zero successes would
give the one-sided 95% binomial upper endpoint 1-0.05^(1/30), about 0.095.
Without an autocorrelation/effective-sample-size certificate, even that
iid statement cannot be applied to Neon's chains. The reported table has
no raw paths, equilibration diagnostics or uncertainty estimates in the
supplied message.

At beta=2.3 the published 0.2156(4) and the reported Neon 0.20532 differ
by 0.01028, or 25.7 of the published standard errors alone. This is not
a significance test (geometry/conventions and Neon's errors are missing),
but the phrase 'highly matching' is not a quantitative validation.

## Decision and link to the current entropy gate

Accept the explicit cheap classical trial and retain the UV-noise warning.
Downgrade the fixed-physical-volume no-monopole collapse, typical global
decoder failure and claimed Poisson rate to CONDITIONAL/UNVERIFIED
DIAGNOSTIC until their actual conditional weights are supplied.
The N1 inference is not a valid reason to label every global-recovery
route REFUTED.

Conversely, local excision by itself supplies neither geometric class
balance nor a small marked reference entropy. The actual conditional
law discipline in NR3–NR5 is the same requirement imposed on the PE2
good-layer count under its thermal-row law. A marginal density or a
classical barrier cannot replace that hypothesis.

This is one genuine ETD cycle. Incidence replay, source attribution
repair and independent review are parts of its return, not extra cycles.
