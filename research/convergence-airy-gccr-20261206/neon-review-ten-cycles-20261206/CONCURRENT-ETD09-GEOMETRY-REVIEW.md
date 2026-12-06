# Concurrent ETD09 R4--R6: scoped independent geometry and source-response review

Reviewer: neon_geometry_audit, a separate active subagent.
Date: 2026-12-06.
Reviewed commit: 4284254e276c0136220b2dd3b7e004c4b99aa3d9.
Reviewed file: research/convergence-airy-gccr-20261206/ETD09-PARITY-ENTROPY-RESPONSE.md,
read through `git show` at the exact commit. Proof review is confined to
R4 (PE4), R5 (PE5) and R6 (PE6), plus the stated common conventions.
This review is not a new ETD cycle and does not modify the repository.

## Verdict

**PASS with the freezing and normalization scope made explicit below.**
The exact thick-layer factorization, classical minimum and mixed-response
constants/signs are correct under their displayed original-Wilson
hypotheses. No extra nonperturbative probability, uniform Laplace bound
or quantum free-energy estimate follows. The main risk is interpreting
R5's construction at the old fine skeleton, where its essential temporal
links remain frozen. An explicit contrasting minimum is given below.

No external proof or author code was replayed in this review. The review
independently derives the incidence, gauge, classical minimization and
mixed-derivative formulas. It makes no external Fable/Lean claim.

## 1. R4: factorization occurs at the genuine coarser skeleton

Let a block interval be [r,r+w] in direction 3, with direction-3 edges
based at z=r,...,r+w-1. Freeze non-3 links at the separator planes z=r
and z=r+w, as well as the endpoint data and discrete labels. The latter
are fixed *base* endpoint data; the allocation bits still prescribe their
marked center flips.

A plaquette containing direction 3 uses two direction-3 links with the
same longitudinal base z. Its non-3 sides are at z and z+1. Thus all its
private variables lie in the one assigned block; any side at a separator
is frozen. A plaquette not containing direction 3 lies in one z-plane,
which is either a private interior plane or wholly frozen. Frozen-only
and half-magnetic endpoint terms must be assigned exactly once. This
proves conditional factorization for the original plaquette action.
It does not prove it for an effective action containing cross-block loops.

If two fine allocations in one block have equal parity, solve the center
site equations recursively with g_r=0. Equal parity is exactly the
condition g_(r+w)=0. A top-endpoint site transformation constant in the
transverse coordinates changes the top 3-link allocation as required.
It leaves top transverse links fixed, including the C0-marked links, and
is the identity at separators. The last direction-2 temporal links at
interior longitudinal planes are changed, but THESE LINKS ARE PRIVATE in
R4. Their Haar integration makes the map legal. The same move is not
legal after conditioning on the original fine LF1 skeleton.

Therefore each block parity has 2^(w-1) equal-weight allocations after
this private integration. The multiplicity is the same in both parities.
The actual coarse skeleton marginal is proportional to its retained
exterior weight times the product of block sums Z_block(+)+Z_block(-),
with the original common label weights retained. Under that marginal,
the block parity signs are conditionally independent.

Let eta_c be the actual forgetting map from the fine skeleton eta_f.
The total parity has conditional mean p_f at eta_f, so the tower property
gives p_c=E[p_f|eta_c]. Since
C''(p)=(1+p^2)/(1-p^2)^2>0, conditional Jensen proves the entropy decrease
E C(p_c)<=E C(p_f), including extended expectations. This does not hold
for an independently chosen coarse sampling law. The displayed R4 uses
the actual pushforward, so this part passes.

## 2. R5: the stated classical minimum is correct on that coarse block

Fix zero magnetic twists and the discrete endpoint mark compatible with
the specified completely flat non-3 top boundary (one can take C0 label
k=0). Work at this fixed label. Keep the rectangle's side direction-2
links and bottom/top transverse links at I, with top 3-links I except for
one marked longitudinal position exp(theta A), identical at each
transverse coordinate. Here A is a unit imaginary quaternion and
0<=theta<=pi.

### 2.1 Lower bound

Each of the N0*N1 direction-(2,3) disks has boundary holonomy with
principal SU(2) angle theta. A shelling or tree-based non-Abelian Stokes
product expresses its boundary holonomy as a product of conjugated
plaquette holonomies. The bi-invariant SU(2) distance gives sum theta_p
>=theta. Each principal plaquette angle is in [0,pi]. Monotonically
reducing them to sum theta can only reduce sum(1-cos theta_p).

For any two remaining angles x,y, x+y<=theta<=pi, so

  cos x+cos y = 2 cos((x+y)/2) cos((x-y)/2)
             <=2 cos((x+y)/2).

Pair averaging therefore does not increase the deficit. Repeated
averaging yields the lower bound A0(1-cos(theta/A0)), A0=nw, on each disk.
The other faces have nonnegative deficit. No convexity on the entire
interval [0,pi] was incorrectly assumed: the fixed total at most pi is
the fact making the pair-averaging step valid.

### 2.2 Achieving the bound and the essential unfrozen links

The uniform-axis configuration

  U3(t,z)=exp(theta*t*A/(n*w)), all other initial links I,

has angle theta/(nw) on every (2,3) face and zero other deficits. At the
top, make the gauge transformation exp(h(z)A), with

  h(0)=0,
  h(z+1)=h(z)+theta/w-theta*1_(z=marked),
  h(w)=0.

It changes the uniform top 3-links to the specified single marked link,
keeps top transverse links I and fixes both separator sides. It also
changes the last temporal links at interior z. Those are private under
R4; their change is essential. Gauge invariance preserves every face
trace. Consequently the exact minimum is

  beta*N0*N1*n*w*(1-cos(theta/(n*w))).

The theta=0 minimum is zero. The periodic transverse directions introduce
no extra cost because the construction is constant in those coordinates.
Endpoint half-magnetic factors are flat in this boundary example.

### 2.3 Concrete guard against the wrong fine-skeleton interpretation

If instead ALL temporal links remain frozen at I as in the fine LF1
conditioning, each longitudinal column is its own length-n chain. Only
the marked top column has boundary angle theta. The same distance and
averaging argument now gives, and a columnwise uniform interpolation
achieves,

  beta*N0*N1*n*(1-cos(theta/n)),

independent of the block width w. For n=w=2 and theta=pi, the coarse
minimum per beta*N0*N1 is 4-2*sqrt(2), whereas the completely frozen-time
minimum is 2. This exact contrast explains why the R4 change of skeleton
cannot be omitted in applying R5.

### 2.4 Laplace and label scope

At fixed finite geometry, the private domain is a compact product of
SU(2)'s with full-support Haar measure and continuous Wilson action.
Its elementary Laplace principle yields

  log[Z(theta=0)/Z(theta=pi)] / beta ->
       N0*N1*n*w*(1-cos(pi/(n*w))).

This is a statement for the specified fixed labels and frozen boundary.
If a common C0 mark is instead summed over, another discrete fiber may
have a different minimum; that summed statement requires a new minimum
calculation. The flat-boundary formulation implicitly fixes the
compatible mark and should say so explicitly during integration.

No uniformity as n,w,N0,N1 grow with beta is established. In particular,
the classical scale beta*N0*N1/(n*w) is not a lower bound for the
simultaneous-refinement quantum free energy. The draft explicitly
retains this limitation, so it is not claiming a confinement no-go.

## 3. R6: the noncommuting response identities and signs

For orthogonal unit imaginary A,B, the quaternion commutator

  g(u,v)=exp(uA)exp(vB)exp(-uA)exp(-vB)

is I on both axes. At all four corners (u,v)=(+-pi/2,+-pi/2), it is -I;
Re g=1-2 sin^2(u) sin^2(v). The U(1) commutator is identically I, so the
algebraic distinction stated in R6 is genuine, without proving a
quantitative SU(2) response bound.

Fix one genuine conditional block, its actual labels and background.
Define Z(g) using the same unnormalized positive integral for every
source g. For noncentral g, boundary-only/half-magnetic terms and any
other endpoint-dependent scalar factors must stay in Z. One may not
normalize the two source sectors separately before differentiating.
At finite geometry the positive smooth integral makes G=log Z smooth
on the compact parameter square.

Let a=pi/2 and F=log Z(I)-log Z(-I). In one dimension,

  f(a)+f(-a)-2f(0)=integral_-a^a (a-|u|) f''(u) du.

Apply it in u and v. The four corners contribute 4 log Z(-I), the four
axis samples contribute -8 log Z(I), and the center contributes
+4 log Z(I). Hence the mixed difference is -4F, proving exactly

  -F = (1/4) integral integral
       (a-|u|)(a-|v|) G_uuvv(u,v) du dv.

The factor 1/4 and sign are both correct.

At the origin, let W be the complete unnormalized log weight on that
same integration space. Since the axes leave every source link unchanged,
W_u=W_v=W_uu=W_vv=0 pointwise there. In the labeled-slot partition
formula for four log-partition derivatives, the only surviving partitions
are the single block uuvv and the TWO pairings (uv)(uv). Therefore

  G_uuvv(0,0)=E W_uuvv+2 Var(W_uv).

No mixed-third/single terms survive because the first derivatives vanish;
no (uu)(vv) term survives either. The variance is evaluated under the
actual g=I conditional law, with all retained labels and scalar weights.
The contact term E W_uuvv can have either sign and cannot be dropped.
The positive variance alone does not decide the integral over the square.

For a direct coefficient control, take any finite base law and
W(u,v)=X uv+Y u^2 v^2/4. Expansion of log E exp W has u^2 v^2 coefficient
E Y/4+Var(X)/2. Multiplying by 2!*2! recovers precisely E Y+2 Var(X).
Likewise G=c+d u^2 v^2 gives mixed integral d*a^4, matching -F exactly.
These elementary controls confirm the combinatorial constants without
using numerical differentiation.

## 4. Downstream consequence and remaining input

R4 supplies a legitimate coarser conditional object and can lower the
collective parity entropy. R5 prevents claiming cheapness uniformly over
arbitrary frozen flat boundaries at fixed high beta. R6 identifies a
signed quantum-response target that retains all local contact terms.
None proves the actual thermal frequency of expensive boundaries,
refinement-uniform mixed-response cancellation, a common marked RG
comparison or the needed heat-trace bound. The physical gate remains OPEN.
