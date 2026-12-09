# SM3 — actual Wilson conditional mixture defeats a global uniform moment price

Status: PROVED-DRAFT. A counterexample to uniformity over frozen
exteriors with the original target class pooled. Not a statement that the
engineered exterior is typical, nor a physical-gap obstruction.

## Trigger and source

SM2 leaves the outer source matrix. Is its price dispensable because every
one-link component has a uniform moment bound? No. The source-normalized
component weights need not be the original weights.

Read van Erven–Harremoes, Renyi Divergence and Kullback–Leibler Divergence,
arXiv:1206.2459v2 https://arxiv.org/pdf/1206.2459 , SectionII Proposition1
and Theorem1 with proof, SectionIII-A Theorem9. Marginal density is a
conditional expectation and its Renyi moment contracts only relative to
the SAME normalized joint density. Independently normalizing every
component changes the comparison. The following construction realizes the
rare-activation mechanism in original Wilson plaquettes.

## Full periodic embedding with equal bare target priors

Use periods (8,8,4,4), target t23 supported at x2=N2-1,x3=N3-1,
and all other twist labels fixed zero. Let the only unfrozen link be the
direction2 link e based at x=(0,0,N2-1,N3-1).
All six three-edge staple paths of e are edge-disjoint except at endpoints.
Initially set every link to identity. The opposite direction2 links at
x+0,x-0,x+1,x-1,x-3 are set respectively to the unit quaternions

\[
 (1,0,0,0),\quad(-1/2,\sqrt3/2,0,0),\quad
 (-1/2,-\sqrt3/2,0,0),\quad(0,0,1,0),\quad(0,0,-1,0).
\]

Their sum is zero. Set the opposite link at x+3 to identity. It is the
staple of the unique target-marked face containing e. Thus the unfrozen
action is exactly s beta u0, and H_s=s beta e0. No incident face is dropped.

There are 64 target faces. Excluding the face containing e, four target
traces affected by the first four assigned links sum to zero. The other
59 target faces can independently be assigned a common trace r by setting
their lower direction2 links to (r,0,0,sqrt(1-r^2)); their upper direction2
links and direction3 links stay identity. None is in a staple path of e.
All nontarget faces affected by these assignments belong to the frozen
common action and remain present.

Fix an integer L>=1, take beta sufficiently large, and set

\[
 \epsilon=\beta^{-2L},\qquad
 C=\frac1{2\beta}\log\frac{1-\epsilon}{\epsilon},\qquad r=C/59.
\]

For |r|<=1 the full action at the frozen exterior is

\[
 S_s(u)=S_{\rm common}+s\beta(C+u_0).
\]

The ORIGINAL equal bare prior on s=+/- consequently gives
P(s=-|exterior)=epsilon, since F0(beta)=F0(-beta). This does not introduce
a new chosen class prior. The posterior is paid by original frozen target
plaquettes.

## Fixed gauge-invariant source and exact blow-up

Take the same label-independent plaquette source in both classes,

\[
 F(U)=(1-\operatorname{Re}U_{p_t})^L=(1-u_0)^L.
\]

It is gauge invariant; the displayed coordinate expression uses the frozen
staple identity, not a change of its definition between classes.
For every integer p>1,

\[
 \frac{E|F|^{2p}}{(E|F|^2)^p}
 \sim
 \frac{2^{2pL}}
 {[\Gamma(2L+3/2)/\Gamma(3/2)+2^{2L}]^p}
 \,\beta^{2L(p-1)}. \tag{SM3.1}
\]

Indeed under p_(+beta e0), beta(1-u0) converges with all fixed moments to
Gamma(3/2,1), by the exact density of SM1 and dominated convergence.
Under p_(-beta e0), 1-u0 tends to2 with all bounded moments.
The rare component contributes epsilon*2^(2pL), whereas the common
component contributes O(beta^(-2pL)); the squared-source normalization is
[Gamma(2L+3/2)/Gamma(3/2)+2^(2L)] beta^(-2L)(1+o(1)).
Dividing proves (SM3.1).

Thus no beta-independent pooled L^(2p)/L2 constant can be deduced from
SM1 uniformly over original frozen exteriors, even with equal bare priors,
one degree-L gauge-invariant source and all original faces retained.
The beta power in the prior pointwise price reflects a real possible
outer/class effect. No rare-class division was used in the signed response;
it is source normalization that exposes the rare component here.

## Consequence for integration

Keep G(z) and the original z law in SM2. One may condition on s and prove a
uniform constant in each sector, but averaging those normalized constants
does not normalize the pooled source. This obstruction does not disprove
a stronger theorem for typical exteriors, prescribed physical sources, or
a source-free original unconditioned Wilson ensemble. Those require new
estimates. Perturbing this frozen example gives finite-beta neighborhoods,
but no lower probability or continuum prevalence is claimed.
