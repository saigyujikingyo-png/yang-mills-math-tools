# ETD30 geometry: single-mark eligibility, actual side faces, and auxiliary-handle compensation

2026-12-08. Supplied live baseline `e3581554d0722292821d91de3c0fea03be494dde`.
All new finite deductions are **PROVED-DRAFT**, pending independent review.
The problem of realizing a contracting word channel in the actual physical
Wilson law is **OPEN**. This note uses actual finite Wilson conditional
integrals and clearly identified Haar controls; neither replaces the other.

The original model is a periodic four-dimensional SU(2) lattice with
`N_i>=4`, probability Haar on links, and
`W_p=(-1)^{t(h)_p} Re(U_p)`. The target is `m=t23`, with equal target prior
at each fixed collection of other labels. Put `M=N0 N1`, `A=N2 N3`.
All other labels and all actual outside/source factors must be retained.
For the explicit coherent fibers below other labels are zero and the source
is one. No assertion about the probability of a coherent frozen exterior is
made. All conditional statements are at fixed finite geometry and beta.

## G1. Two parallel target tori do not supply a one-mark genus-two channel

Let `t23` be the standard closed F2 two-cochain supported on the `23`
plaquettes with `x2=N2-1,x3=N3-1`, one at every transverse `y=(x0,x1)`.
It pairs to one with every coordinate `23` torus. If two parallel tori are
joined by a tube into an oriented genus-two surface, its ambient mod-two
homology class is the sum of the two torus classes. Consequently

\[
\langle t_{23},[\Sigma_2]\rangle=1+1=0\pmod2. \tag{G1}
\]

The connecting tube does not change that class: its added boundary terms
pair to zero with a closed cochain. This argument also applies if either
torus orientation is reversed, since the target charge is mod two.

There is a direct holonomy check. On an exactly corrected-flat field, base
the two torus loops at a common root using actual transports. Each handle
commutator equals `s I`, with `s=(-1)^m`; conjugating it to the common root
does not change a central element. Their sequential product equals `I`.
It does not retain the single target sign. This is a word/charge test, not a
claim about nonflat Wilson probabilities.

Thus two parallel copies of the original target torus cannot be substituted
for the four independent generators in a genus-two terminal law
`p2((-1)^m U)` with a single target mark. A candidate surface must instead
have total pairing one. For example, a target handle plus a homologically
trivial added handle passes this necessary charge test. The added handle's
actual link distribution and all side-face weights are still unpaid.

The distinction is independent of the algebraic word-density question.
Frobenius's genus-two formula requires four independent Haar generators;
Magee--Puder explicitly state the distinct-generator hypothesis in Theorem
1.1. Parallel conditional observations of the same label are multiplied as
likelihoods, not convolved as a single terminal group element.

### G1a. A mixed-plane shared-generator candidate passes the charge test

The preceding obstruction does not exclude every two-handle word. Let P,
Q and R be based direction-2, direction-0 and direction-3 holonomies at
one common lattice vertex. The formal surface class
`[Sigma20]+[Sigma23]` has target pairing one and `t20` pairing one. Write
`k=t20=t02` for the already retained other center label. On exactly
corrected-flat fields,

\[
 [P,Q]=(-1)^k I,\qquad [P,R]=(-1)^m I,\qquad
 (-1)^k[P,Q][P,R]=(-1)^m I. \tag{G1a}
\]

Thus the known other label can correct the terminal sign, provided its
original action and prior are retained. A homologically trivial added
handle is sufficient for total target charge one, but is not necessary.

There is a precise geometric qualification. The two coordinate tori at
the same root intersect along the entire direction-2 circle P. One may
regard the sequential word as the boundary word of an abstract punctured
genus-two surface mapped into the lattice complex with both first handle
generators mapped to P. This is a map with repeated physical edges, not
an embedded surface with four distinct link-supported generators. It is
therefore the shared-generator word `[P,Q][P,R]`, not the independent
four-Haar genus-two word. If the two tori are displaced and connected to
make disjoint handles, the two transported P loops are different variables;
equating them in a curved field requires the intervening strip holonomy.

The two coincident planes also have mixed original `03` faces meeting
private edges from both planes. Their weights couple Q/R paths. Every
shared edge, all these mixed faces, the boundary transports, and the
other label k must be retained in an actual integral. Moreover a region
consisting only of these two planes leaves an untouched distant `23`
torus and still fails the global coverage test G2. The word is a nonempty
geometric candidate for the target charge, not yet a terminal-only
representation of the complete four-dimensional class likelihood.

The exact-flat relations are consistent for all four values of (k,m):
choose direction-2 wrap holonomy `P=i`, direction-0 wrap holonomy
`Q=j` if k=1 and I otherwise, and direction-3 wrap holonomy `R=j` if m=1
and I otherwise, with all other links I. Then Q and R commute and all
corrected original plaquettes are I. These are algebraic controls, not
an assertion of positive flat-event probability at finite coupling.

## G2. A general private-region coverage test for the global mark

For a set R of private links, let `I(R)` be all original plaquettes incident
to at least one link in R. Suppose there is a closed `23` two-cycle z,
homologous to the fundamental torus, whose faces avoid `I(R)`. Then no
cohomologous representative of `t23` can have its entire support in `I(R)`.

Indeed, if `t'=t23+delta alpha` were so supported, closure of z would give

\[
1=\langle t_{23},z\rangle
=\langle t',z\rangle=0. \tag{G2}
\]

Therefore such a private region cannot contain **all explicit target
couplings** after a mere center-coboundary relocation. Some target-dependent
factor remains outside and must be kept. This does not rule out a more
general change of variables or an outer signed cancellation; it rules out
discarding that remaining factor in a terminal-only reference embedding.

A private region localized in a proper small transverse neighborhood leaves
a distant `23` torus untouched and fails this test. The test permits every
coboundary representative, so choosing a different visible seam does not
evade it.

## G3. Exact original-Wilson fiber of one complete transverse plane

Choose a transverse site `y0`. Let R be **every direction-2 and direction-3
link in the whole periodic 23 plane at y0**, including both wraps. Freeze all
other links to I. There are `2A` private links.

Every original plaquette belongs to exactly one of these cases:

| Plaquette type | Private incidence | Contribution |
|---|---:|---|
| 23 at y0 | four private links | actual two-dimensional plaquette word |
| 02 or 12 touching a private direction-2 link | one | `Re U_e` |
| 03 or 13 touching a private direction-3 link | one | `Re U_e` |
| 01 | zero | outside constant |
| 23 at y different from y0 | zero | outside constant, including its target face |

Each private link occurs in two plane plaquettes and four mixed transverse
plaquettes. The latter are **8A distinct original faces**, and each has one
private link. Hence, up to a positive constant independent of m and R,

\[
\boxed{
 Z_m(z=I)=e^{\beta(-1)^m(M-1)}
 \int_{SU(2)^{2A}}
 \exp\!\left\{\beta\left[
  \sum_{p\subset y0}(-1)^{m\mathbf1_{p=p_*}}\operatorname{Re}U_p
  +4\sum_{e\in R}\operatorname{Re}U_e\right]\right\}\,dU_R.
} \tag{G3}
\]

Here `p_*` is the unique target-stack face in that plane. This is an exact
conditional integral of the original isotropic four-dimensional action.
It has both a strong side-field term and `M-1` target factors outside.
Neither can be removed by citing a two-dimensional surface-word formula.

For arbitrary frozen outside links, the four side contributions at each
private edge form its actual four-staple field, rather than `4 Re U_e`.
They remain inside the integral. A source supported outside R is a retained
outside multiplier. A source involving private links belongs inside and can
also obstruct any further factorization.

Gauge contraction of a spanning tree preserves product Haar on a graph,
but it transports **all** action and source words. In this conditional fiber,
the transverse outside links have already been fixed. A gauge change at an
interior plane vertex also changes its frozen transverse links; one cannot
use the isolated two-dimensional gauge redundancy to discard the side
fields while keeping that same exterior. A global gauge-coordinate change
is allowed if the exterior and its true induced law are transformed too.

If r transverse planes are chosen with no transverse nearest-neighbor pair,
no original plaquette contains private links from two different planes.
Their conditional integrals factor at fixed exterior, but every factor has
the **same m**:

\[
Z_m(z)=C_m(z)\prod_{j=1}^r K_{m,j}(z). \tag{G4}
\]

In the coherent case above `C_m` contains `exp[beta(-1)^m(M-r)]`.
This is a product of class likelihoods; it is not the convolution density
of a product of r independent commutators. For instance identical positive
ratios `K0/K1=r0` produce ratio `r0^r` before the outside factor. No
independent or reference replacement of the actual outer law is made here.

## G4. Actual isolated-link fibers sharply break the new shared-word Haar law

The shared word `W=[P,Q][P,R]` has a center-even output law when P,Q,R are
independent Haar. Its Schur/Adams proof was independently obtained by this
geometry review and the parallel literature line; the final detailed proof
is in [WEIGHTED-WORD-CHANNEL.md, W1](WEIGHTED-WORD-CHANNEL.md).
It is one shared result,
not an extra counted ETD cycle here.

An explicit original-Wilson fiber demonstrates the cost of realizing that
Haar hypothesis. Select three distinct direction-0 links at bases
`(0,0,0,0)`, `(2,0,0,0)`, `(4,0,0,0)` on a torus with `N0>=6`. No original
plaquette contains two of them. Freeze every other link to I, set all
labels zero, and keep source one. Each selected link appears in precisely
six original faces, all with half-trace `Re U`. Therefore the **exact**
conditional law is

\[
d\mu(P,Q,R)=p_h(P)p_h(Q)p_h(R)dP\,dQ\,dR,
\quad p_h(U)=\frac{e^{h\operatorname{Re}U}}{F_0(h)},
\quad h=6\beta. \tag{G5}
\]

The three coordinates really are conditionally independent; they are not
Haar at beta>0. Their based loop realizations use retained closing paths;
the remaining lattice graph is connected and all such retained paths have
holonomy I in this coherent fiber. This local region does not meet the
global-mark test G2, and the word is not being relabeled as the target m.

For unit quaternions p,q,

\[
|[p,q]-I|=|pq-qp|=2|\operatorname{Im}p\times\operatorname{Im}q|.
\]

Consequently

\[
1-\operatorname{Re}W
\le4|\operatorname{Im}P|^2
       (|\operatorname{Im}Q|^2+|\operatorname{Im}R|^2).
\]

Sphere integration by parts gives
`E_p_h |Im U|^2=3 A(h)/h`, with `A=I2/I1`. Using the actual conditional
independence in (G5),

\[
\boxed{
\mathbb E_{\mu}[1-\operatorname{Re}W]
\le\frac{72 A(6\beta)^2}{(6\beta)^2}
\le\frac2{\beta^2}.
} \tag{G6}
\]

Thus the actual conditional word concentrates near I, whereas the Haar
shared-word law has `E Re W=0` by center symmetry. In total-variation
convention `TV=sup_A |mu(A)-nu(A)|`, its distance from any center-even law
is at least `max(0,1/2-1/beta^2)`. This is a fixed-exterior counterexample to
a uniform free-Haar substitution, not a statement about typical Wilson
exteriors or the full global class bias.

At a fixed finite beta>sqrt(2), the strictly positive lower bound
`E Re W >= 1-2/beta^2` also persists on a sufficiently small open neighborhood
of this exterior. Finite-volume conditional moments are continuous in the
retained links, and the finite-beta Wilson exterior marginal has a strictly
positive density. Consequently an exact center-even conditional-word claim
cannot hold for almost every exterior either. This supplies no lower bound
on that neighborhood's probability uniform in beta, volume or lattice
spacing, and no obstruction to an actual high-probability or signed method.

## G5. An auxiliary Haar handle has an explicit compensating weight

Start with the single-commutator probability density p1 relative to group
Haar and a strictly positive terminal weight W. Add an independent auxiliary
commutator D with the same law p1 and write the new raw terminal as `U=C D`.
The unweighted pushforward is `p2=p1*p1`. The original class masses are

\[
Z_m=\int p_1(C)W((-1)^m C)\,dC.
\]

Adding D changes none of these masses. On the **corrected** terminal
`x=(-1)^m CD`, exact disintegration gives

\[
 Z_m=\int W(x)p_2((-1)^m x)r_m(x)\,dx,
\]
\[
\boxed{
r_m(x)=
\frac{\int p_1(C)p_1(C^{-1}(-1)^m x)
                 W((-1)^m C)\,dC}
     {W(x)p_2((-1)^m x)}.
} \tag{G7}
\]

This is the missing compensation, including its true normalization. No
approximation or new independent physical handle has been introduced.

Take `W(x)=exp(t Re x)`. The inherited exact formulas are in
[ETD28 COMMUTATOR-CHANNEL, C1-C2](../etd28-signed-quotient-20261208/COMMUTATOR-CHANNEL.md).
Its single-commutator masses are

\[
K_+(t)=(e^t-I_0(t))/t,\qquad K_-(t)=(I_0(t)-e^{-t})/t.
\]

If a uniform relative bound `|log(r0/r1)|<=Delta` held, the genuine p2
odd-channel bound `1/3`, equivalently `1/2 <= p2(x)/p2(-x) <= 2`, would imply

\[
\boxed{
\Delta\ge
\max\{0,\log(K_+(t)/K_-(t))-\log2\}
=\tfrac12\log(2\pi t)-\log2+o(1).
} \tag{G8}
\]

Thus it cannot remain uniformly small as t grows. This conclusion does not
use any unproved Wilson comparison: it is an exact augmentation control.

The compensation can be inspected at a definite terminal. For SU(2)
eigenangle theta, `p1(theta)=(pi-theta)/(2 sin theta)`. At corrected x=I,
the Weyl integral in (G7), using `p2(I)=pi^2/6` and `p2(-I)=pi^2/12`, gives

\[
\boxed{
\frac{r_0(I)}{r_1(I)}
=\frac12
\frac{\int_0^\pi(\pi-\theta)^2e^{t\cos\theta}\,d\theta}
     {\int_0^\pi\theta(\pi-\theta)e^{t\cos\theta}\,d\theta}
\sim\frac{\pi^{3/2}}{2\sqrt2}\sqrt t.
} \tag{G9}
\]

The asymptotic follows by theta=`v/sqrt(t)` in the two positive integrals.
At t=0 the ratio is one. The divergent relative compensation restores the
original single-handle bias; deleting it would change the integral.

## Executed finite checks

`word_geometry_checks.py` completed successfully with the retained log
`word_geometry_checks.log`. It checked 2,048 exact F2 cube closures, 16
target-torus pairings, the parallel and mixed-plane charges, and all
6,144 original plaquettes of the four mixed-plane corrected-flat controls.
It also checked 32 full original-Wilson one-/two-plane action identities
and four isolated-link action identities (58,368 original-plaquette
evaluations; maximum absolute action error `9.10e-13`). The mixed-plane
private region on the 4^4 control lattice has 60 links, 200 one-private-edge
faces, 16 two-private-edge `03` faces, and 32 four-private-edge faces.

The remaining controls comprise 2,000 deterministic quaternion word
inequalities, five continuous Bessel-moment quadratures (maximum error
`1.12e-16`), and seven continuous auxiliary-compensation parameter values.
For example, `r0(I)/r1(I)=62.77468...` at t=1024. No random field samples
from the interacting Wilson Gibbs law were generated. Floating checks
support the analytic derivations; they are not interval proofs.

## Admission gate that remains open

A useful actual-Wilson implementation must simultaneously provide:

1. A private link region and word carrying **one total target charge**,
   with every outside target factor retained or legally moved into it.
2. A genuine Haar-preserving coordinate map and all original side, boundary
   and source words after that map; independence of a base measure alone
   does not eliminate their conditional density.
3. A common corrected-terminal weight and a controlled actual relative
   residual, or an independently proved signed cancellation under its
   true joint law. Auxiliary handles must include (G7)-type compensation.

G1-G9 give concrete rejection tests and an exact microscopic side-weight
model. They do not construct a physical-scale admissible genus-two or
shared-generator Wilson channel. That construction, all required sources,
physical transfer matching and the continuum limit remain **OPEN**.

## Primary sources actually read

- Magee--Puder, *Surface Words are Determined by Word Measures on Groups*,
  <https://arxiv.org/pdf/1902.04873>, Theorem 1.1, distinct-generator clause,
  and its word-measure setup. This supplies the exact independent-Haar
  hypothesis, not an interacting Wilson theorem.
- de Forcrand--Jahn, *Comparison of SO(3) and SU(2) Lattice Gauge Theory*,
  <https://arxiv.org/pdf/hep-lat/0211004>, section 2, equations (3)-(6), and
  equations (16)-(19). Center-stack and classical holonomy context; no
  universality or statistical flatness claim is imported.
- Kopp--Wiltshire-Gordon, *Word-Induced Measures on Compact Groups*,
  <https://arxiv.org/pdf/1102.4353>, Proposition 2.2, Corollary 2.3,
  Lemma 2.4, and Theorem 4.1. These justify what graph contraction preserves
  for product Haar and why changing the word/surface requires an audit.
- Luescher--Weisz, *Locality and exponential error reduction in numerical
  lattice gauge theory*, <https://arxiv.org/pdf/hep-lat/0108014>, section 3.2,
  equation (3.6), and section 3.3. All action terms involving private links,
  conditional normalizers and boundary dependence are retained. Its
  multilevel algorithm is not a proof of our dynamical gate.

SciSpace was used for discovery of the word-measure and multilevel papers;
the mathematical source scope above is based on the actual original PDFs.
The root round ledger owns any cross-lab methodological refresh. No external
model, Lean verification or interacting Gibbs sampling is claimed here.
