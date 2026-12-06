# CM01 — whole-slice tree-frame certificates are rare under the actual Wilson bridge

2026-12-06. Baseline 15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9.
Gate P1-PHYSICAL-BRIDGE-RATE. Status REVIEWED within the finite hypotheses
below; see CM01-INDEPENDENT-REVIEW.md and INTEGRATION-REVIEW.md.
This is one genuine obstacle → retrieval/distillation → reattack cycle.
It bounds the probability of a specified sufficient geometric certificate;
it does not bound the probability of actual kernel contraction.

## 1. Actual event and actual law

Use the original isotropic SU(2) Wilson action on the finite four-torus,
with distinct positive links and periods at least two. Keep the positive
even-slab mixture and restored private links/twist bits of ETD07 MT1/GF3.
Let B be an internal transverse slice of a fixed-endpoint even bridge,
or any slice of the periodic even path. Its graph has V vertices, 3V
positive edges, maximum degree six (parallel edges retained), and
K=2V+1 non-tree edges.

Fix a root. Let T range over spanning trees avoiding the target 3-wrap
edges. Such trees exist because cutting those edges leaves a connected
graph. For each fixed T, gauge its edges to I by recursively defined
g_x. On each non-tree edge write the resulting quaternion as
B'_e=(a_e,v_e). For n in S2 define

$$
 d_{e,T}(n)=
 \begin{cases}
 |v_e\times n|,&\tau_e=+1,\\
 \sqrt{a_e^2+(v_e\cdot n)^2},&\tau_e=-1,
 \end{cases}
 \qquad D_T(n)=\sum_{e\notin T}d_{e,T}(n).
 \tag{CM1}
$$

ETD07's one-sided change of private variables gives the actual conditional
slab ratio bound
$$
 |b_i(A,B)|\le\tanh[\beta D_T(n)].
 \tag{CM2}
$$
All temporal signs are retained. This uses either a left or, on the other
boundary, a right quaternion frame; no assumption on the opposite boundary.

For L>0 put
$$
 {\cal A}_L(B)=\{\exists T,\ n\in S^2:D_T(n)\le L\}.
 \tag{CM3}
$$
A good slice obtained from this certificate with fixed r<1 is contained
in ${\cal A}_{\operatorname{atanh}(r)/\beta}$, for beta>0.
The GF2 quadratic certificate is included since
$\sum d_e\le\sqrt{K\sum d_e^2}$.
The event allows arbitrary data-dependent choice of the axis and tree;
it does not cover arbitrary vertexwise frames or coarse nonlocal actions.

## 2. The retrieval that changes the attack

The previous finite-energy lower bound degenerates, but that alone does
not say the actual event is rare. ETD targeted the exact SU(2) heatbath
conditional law and concentration functions rather than another improvement
of the exponential lower-bound constant.

Actual sources: the primary Grid Python Toolkit heatbath implementation
states its exponential staple law and Kennedy–Pendleton provenance;
NIST DLMF 10.32.2 supplies the S3/Bessel normalization. The original
1985 publisher PDF was inaccessible; its abstract was not substituted for
a proof. Source/read details are in CM01-SOURCES.md.

Distilled operation: use the normalized single-link exponential family
to obtain a polynomial density upper bound, then tensorize only this
conditional bound. No independence assumption for the interacting law.
The finite tube/simplex/covering proof below is written out directly.

## 3. A conditional density ceiling, not a flat-law substitution

### CM-A. One free link

Condition all other fine links and every positive-mixture twist bit.
A given link appears in at most six plaquettes. Its Haar density is
$$
 f_h(u)=e^{h\cdot u}/Z(|h|),\qquad u\in S^3,\quad |h|\le6\beta,
 \qquad Z(\kappa)=\frac{2I_1(\kappa)}{\kappa},
 \tag{CM4}
$$
with Z(0)=1. Signed plaquettes merely change the six staple directions;
their norms remain one. At period two the parallel positive links stay
distinct, so a plaquette does not contain the same free link twice.

There is an elementary uniform upper bound
$$
 \boxed{\|f_h\|_\infty\le {\cal D}_\beta
       :=32(1+6\beta)^{3/2}.}                 \tag{CM5}
$$

**Proof.** Rotate h to the north pole and set
$\theta=(1+\kappa)^{-1/2}\le1$.
Normalized S3 cap measure is
$(2/\pi)\int_0^\theta\sin^2t\,dt\ge\theta^3/(6\pi)$,
using $\sin t\ge t/2$ on [0,1].
On that cap, $u_0\ge1-\theta^2/2$. Hence
$$
 Z(\kappa)\ge e^\kappa e^{-1/2}
             [6\pi(1+\kappa)^{3/2}]^{-1}.
$$
Divide the maximum numerator $e^\kappa$ by this lower bound.
The harmless round constant follows from
$6\pi\sqrt e<6(22/7)(5/3)<32$. ∎

A mixture of these one-link conditional laws still obeys CM5.
Consequently the same ceiling holds after forgetting some private links
or positive-mixture twist bits, or conditioning only on a subset of the
other variables. This is the step that retains the actual even law.

### CM-B. Several chord links

Fix a tree and condition its link values and all data outside the slice.
Disintegrate the joint law of its K chord links in any order. Each
successive conditional density is a mixture of full one-link conditionals
and is bounded by ${\cal D}_\beta$. Therefore
$$
 \frac{d\Pr_{\rm actual}(B_{\rm chord}\mid
                 B_{\rm tree},\ {\rm exterior})}
      {d{\rm Haar}^{\otimes K}}\le {\cal D}_\beta^K.
 \tag{CM6}
$$
Tree gauge is left/right multiplication by matrices fixed by tree links,
so it preserves this reference product Haar. It does not remove the
Wilson interaction. Uniformity permits subsequent averaging over the
tree and exterior with their actual weights.

This assertion is for a free/internal slice. It must not be applied to
a fixed endpoint slice, nor to an arbitrary reweighted exterior that has
not been represented by the original positive Wilson mixture.

## 4. Haar volume of the certificate and adaptive-axis price

For fixed T,n, both signs in CM1 measure projection onto a fixed real
two-plane of a Haar S3 quaternion. Thus d_e^2 is uniform on [0,1].
The chord links are independent only in this reference calculation.

For L>=0,
$$
 \Pr_{\rm Haar}(D_T(n)\le L)
 \le \frac{2^K L^{2K}}{(2K)!}.
 \tag{CM7}
$$
For L<=1 this is equality. Indeed integrate the density
$\prod_e2d_e\,dd_e$ over the simplex $\sum d_e\le L$;
extending each d_e from [0,1] to [0,infinity) gives the upper bound for
general L. The Dirichlet-simplex integral is $L^{2K}/(2K)!$.

Each d_e(n) is 1-Lipschitz in Euclidean chordal distance on S2.
For 0<epsilon<=1, an epsilon-net exists with at most
$\lceil16/\epsilon^2\rceil$ points: a maximal separated set has disjoint
spherical caps of chordal radius epsilon/2, each of area
$\pi\epsilon^2/4$, while the sphere area is 4pi.
The net is fixed, not fitted to B.

If 0<L<=K, choose epsilon=L/K. Any axis witnessing D_T(n)<=L has a
net point n' with D_T(n')<=2L. CM6, CM7 and the union bound yield
$$
 \Pr_{\rm actual}(\exists n:D_T(n)\le L\mid{\rm exterior})
 \le
 \left\lceil\frac{16K^2}{L^2}\right\rceil
 \frac{(8{\cal D}_\beta)^K L^{2K}}{(2K)!}.       \tag{CM8}
$$
No union over independent events or independent gauge backgrounds is used.

The number of rooted spanning trees is at most $6^{V-1}$:
each non-root vertex chooses one of at most six outgoing parent ports.
Parallel links count as distinct ports. Invalid choices only overcount.
Thus all allowed adaptive tree choices obey the main theorem
$$
 \boxed{
 \Pr_{\rm even}({\cal A}_L(B)\mid\hbox{all other slices})
 \le
 \min\!\left\{1,\,
 6^{V-1}\left\lceil\frac{16K^2}{L^2}\right\rceil
 \frac{(8{\cal D}_\beta)^K L^{2K}}{(2K)!}
 \right\}.}
 \tag{CM9}
$$
It also holds under less conditioning and after the actual static
background average. An event choosing either boundary slice is bounded
by the sum of the two valid marginal bounds, when both are free.

## 5. A fully rational nontrivial bound at the existing diagnostic geometry

Take beta=23/10, V=128, K=257, and r=1/2.
The inequalities
$$
 \log3<11/10,\qquad
 L=\frac{11}{46}>\frac{\operatorname{atanh}(1/2)}{\beta},
 \qquad
 \sqrt{1+6\beta}<77/20
$$
are certified by rational log series and squaring. Hence use
$$
 {\cal D}_\beta<
 32(74/5)(77/20)=45584/25,\quad
 \left\lceil16K^2/L^2\right\rceil=18480620.
$$
The resulting CM9 upper bound is the exact rational number
$$
 6^{127}\,18480620\,
 (8\cdot45584/25)^{257}
 (11/46)^{514}/514! <10^{-300}.
 \tag{CM10}
$$
The executable accepts this by integer cross multiplication. Its optional
floating log10 display is about -315.11 and is not the acceptance test.

This is an upper bound under the actual Wilson even path/bridge,
uniform in the other slices. It applies even after optimizing over
all allowed spanning trees and all axes. In this precise certificate
family the difficulty is not only a pessimistic lower-probability bound.

## 6. Refinement audit and proper conclusion

For beta bounded away from zero and L=h/beta with fixed h>0, Stirling's
elementary factorial lower bound shows the logarithm of the CM9 expression
is at most
$$
 -2K\log K-\tfrac12 K\log\beta+O(K)
 +O(\log K+\log\beta),\qquad K=2V+1,
 \tag{CM11}
$$
where constants may depend on h and a positive lower bound on beta.
Along V of order a^-3 and beta of order log(1/a), this tends to minus
infinity at order V log V. Optimizing over all tree choices costs only
exp(O(V)) and cannot remove it. A polynomial number of time slices
cannot make these fixed-r certificates typical.

CM9 does not upper-bound the true probability that |b_i| is small:
other maps, coherent integration and marked coarse kernels can contract
where this sufficient global geometric test fails. It does not disprove
confinement or a physical mass gap. It rejects using this whole-slice
microscopic alignment event as a refinement-uniform positive-density
mechanism. The next attack must measure a surviving/coarse conditional
loss or a relative signed-loop effect without imposing all these raw
codimension-two constraints simultaneously.

For a blocked action, CM4 cannot be asserted without a paid comparison:
nonlocal center-sensitive interactions can change the single-link
conditional density. That is precisely where relative-law and
capacity/occupation chains in this round must carry the argument.
