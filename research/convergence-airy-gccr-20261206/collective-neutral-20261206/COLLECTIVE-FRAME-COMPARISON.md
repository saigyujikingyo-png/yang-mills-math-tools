# Collective frame exchange on an actual Wilson path block

2026-12-06. Independent continuation of CB4-AFFINE-BLOCK-PAIR.md at
repository baseline d4aadd54. No existing repository file was modified.

**Result.** A three-link, sixteen-face Wilson block admits a collective
leaf-exchange comparison that can cancel two large local fields exactly.
An optimized field-preserving O(4) construction enlarges its zero-cost
set. The comparison has an explicit holonomy cost on a cycle and a fully
paid positive finite-energy neighborhood on the original Wilson law.
That neighborhood probability is strongly beta-dependent. The two-face
sign reversal is a local comparison and is **not automatically a tube's
magnetic sector exchange**. This distinction remains an unpaid global
interface, not a convention that can be removed from the statement.

## 1. The actual three-link / sixteen-face geometry

On the 4^4 periodic lattice erase the three directed links

    leaf u:   ((0,0,0,0), direction 1),
    center v: ((0,0,0,0), direction 0),
    leaf w:   ((1,0,0,0), direction 2).

All other SU(2) links form the frozen skeleton Y. Exactly sixteen
original Wilson faces touch these links. Five contain only u, four only
v, five only w, one contains u,v, and one contains v,w. No face contains
u,w or three or four private links. Thus the conditional action is
exactly a path, not an approximation that discards multilinear terms:

    H_u.u + H_v.v + H_w.w + J_L u^T R_L v + J_R v^T R_R w,

where unit quaternions are vectors in S^3, R_L,R_R are orthogonal, and
J_L=J_R=beta for isotropic Wilson. The fields include beta. Their norms
are bounded by 5 beta, 4 beta, 5 beta respectively.

Transport the leaf variables to the central frame:

    u_new=R_L^T u,  w_new=R_R w,
    H_L=R_L^T H_u,  H_R=R_R H_w,  H_C=H_v.

After renaming u_new,w_new, the two conditional comparison integrals are

    Z_sigma(Y)= integral_(S^3)^3 exp[H_L.u+H_C.v+H_R.w
                         +sigma(J_L u.v+J_R v.w)] du dv dw,
    B(Y)=(Z_+(Y)-Z_-(Y))/(Z_+(Y)+Z_-(Y)).

Haar measures are probability Haar. All unaffected Wilson factors are
the same common multiplier in both sectors. No separate normalization is
introduced for the two sectors. These sectors toggle both shared faces
and leave every single-link staple unchanged.

The construction works for J_L,J_R>=0; signs may first be transported
into the orthogonal matrices. A later formula involving sqrt(J_L J_R)
must not be used for opposite-sign unabsorbed coefficients.

## 2. Exact aggregate-field cancellation by exchange

The map

    Psi(u,v,w)=(-w,v,-u)

is an involution preserving product Haar. Its effect on the exponent is
an exact leaf exchange. Comparing the transformed plus action with the
minus action gives the uniform bound

    |log Z_+-log Z_-|
       <=2||H_L+H_R||+2|J_L-J_R|.                       (CE1)

Indeed, the linear-field discrepancy is
`-(H_L+H_R).(u+w)`, while the two coupling discrepancies have total
absolute size at most `2|J_L-J_R|`. The central field cancels exactly,
with no restriction on its magnitude or direction.

Consequently

    |B(Y)| <= tanh(||H_L+H_R||+|J_L-J_R|).

In particular, if H_R=-H_L and J_L=J_R, then Z_+=Z_- exactly, at every
field strength and every J. The individual leaf fields may be arbitrarily
large; their common magnitude does not enter CE1. This is a collective
exchange mechanism rather than two separate single-edge reflection bounds.

There is also a direct integral check. Integrating the two leaves gives

    Z_sigma=integral exp(H_C.v)
       Z4(||H_L+sigma J v||) Z4(||-H_L+sigma J v||) dv

under these exact balance conditions. The two radial factors exchange
when sigma changes sign, pointwise in v.

## 3. Optimal angular mismatch within the exchange-frame construction

Assume H_L=r a, H_R=t c, H_C=s b with a,b,c unit vectors and r,t,s>0.
Zero fields can be treated by CE1 or by a limiting choice of direction.
Write

    x=a.b, y=c.b,
    alpha=a-x b, gamma=c-y b,
    delta^2=(x+y)^2+(sqrt(1-x^2)-sqrt(1-y^2))^2.          (CE2)

Construct an orthogonal involution Q as follows. It flips b. On b^perp,
take the Householder reflection that exchanges the unit directions of
alpha and gamma. If they coincide, use the identity there. If one
perpendicular component is zero, any suitable orthogonal involution on
b^perp suffices. Thus

    Q^2=I, Q^T=Q, Qb=-b,
    ||a-Qc||=delta.

This delta is the exact minimum of ||a-Qc|| over orthogonal Q satisfying
Qb=-b. The b component of the difference is forced to be x+y; on b^perp
the two lengths cannot approach more closely than | ||alpha||-||gamma|| |.
The stated reflection attains both lower bounds simultaneously, and can
be chosen involutive. This is an optimal mismatch statement within this
frame problem, not a claim to solve the unrestricted partition-ratio
optimization.

Let R be the plane rotation carrying Qc to a and acting as the identity
on its orthogonal complement. At antipodal arguments use a half-turn in
any plane containing them. Put L=RQ. Then

    Lc=a,  ||L-Q||=||R-I||=delta.

The map

    Psi(u,v,w)=(Lw,-Qv,L^T u)                            (CE3)

is a product-Haar-preserving involution. The central field is fixed and
the two leaf field directions match exactly; only their magnitudes are
exchanged. Its linear-field cost is therefore 2|r-t|, independent of
their mean size. The two coupling residual matrices have operator norm
at most

    sqrt((J_L-J_R)^2+J_L J_R delta^2).

This follows because R is a single plane rotation: its worst spectral
angle has chord delta, and
`||J_L I-J_R R||^2=(J_L-J_R)^2+J_L J_R delta^2` for nonnegative J's.
The other residual is conjugate to the analogous matrix with J_L,J_R
interchanged. Hence

    |log Z_+-log Z_-|
      <=2|r-t|+2 sqrt((J_L-J_R)^2+J_L J_R delta^2).       (CE4)

Take the smaller of CE1, CE4 and any independently valid trivial bound.
For equal leaf magnitudes and J_L=J_R=J,

    |B(Y)|<=tanh(J delta).

The zero-cost angular condition is simply y=-x. It permits a and c to
have nonzero, opposite projections on the central field; neither edge
needs to have orthogonal strong fields. This genuinely enlarges the
single-pair zero set. It still requires the exact exchange structure,
matching leaf magnitudes, and matching couplings.

## 4. A cycle: exact residual and an actual analytic obstruction

Add the common closing interaction K u^T H w, H orthogonal. Under CE3 it
becomes

    K u^T L H^T L w.

The rightmost matrix is L, not L^T: exchange of the leaves reverses the
orientation of the closing edge. Therefore an additional valid cost is

    |K| ||L H^T L-H||.                                  (CE5)

At an exact balanced frame L=Q, zero cost additionally requires
`Q H^T Q=H`. This is a holonomy-reversal condition. A tree calculation
does not supply it. If H=I the condition holds at the zero-cost frame;
for a nontrivial H it can fail.

### Concrete rational frame / holonomy control

Take b=e0, a=(3/5)e0+(4/5)e1, c=-a, and equal leaf fields r>0. Let the
central field be s b, s>0. On the e0,e1 plane take

    H=[[3/5,-4/5],[4/5,3/5]],

and let H be identity on the other two coordinates. An exact zero-cost
exchange frame of CE3 must flip b and a, hence is -I on this plane.
Consequently its closing
residual is at least, and for Q=-I exactly,

    ||Q H^T Q-H||=8/5.

The failure is not merely a limitation of an upper bound. Define

    Z(J,K)=integral exp[r a.u+s b.v+r c.w
                         +J v.(u+w)+K u^T H w] du dv dw,
    F(J,K)=log Z(J,K)-log Z(-J,K).

At K=0 the exchange gives F(J,0)=0 for every J. But its exact mixed
derivative at J=K=0 is positive. Let m(r)=d log Z4(r)/dr>0. The radial
Hessian gives the tilted sphere covariance

    C_a=(m(r)/r) I+(m'(r)-m(r)/r) aa^T.

Using independence at J=K=0 and c=-a,

    partial_J partial_K F(0,0)
       =2 m(s) m(r)^2/r * b.(Hc+H^T a)
       =(64/25) m(s) m(r)^2/r >0.                       (CE6)

Thus an arbitrarily small closing coupling can break the exact path
balance. This is a reduced pair-cycle analytic countercontrol. An actual
Wilson cycle may also have three- or four-private-link faces, which must
be included using the next section. No distributional assumption on H
or on field directions is used.

## 5. Keeping all original multilinear Wilson faces

The sixteen-face geometry in section 1 is exactly pair-only. In another
block this fact must be checked rather than assumed. At a fixed skeleton,
each ordinary Wilson face is a real multilinear tensor in its distinct
private unit quaternions, with degree at most four. Group all terms with
the same private index set I into a tensor T_I^sigma. Under an orthogonal
map plus permutation, transform all tensor slots and reorder the indices.
Let D_I be the transformed plus tensor minus the actual minus tensor.

The extra action discrepancy has the rigorous bound

    E_extra(Y)<=sum_I ||D_I||_injective
                <=sum_I ||D_I||_Frobenius.              (CE7)

Every slot still ranges over a unit S^3 vector. A simpler fallback for an
unmatched Wilson face is 2 beta; count every affected face once. This
also pays sign changes not covered by the two desired path couplings.
The full partition-ratio bound adds E_extra to CE1 or CE4/CE5. This is
an explicit computable tensor ledger, not deletion of the higher terms.

### Why the local double flip is not a magnetic tube certificate

On the verified path the shared faces are of types 01 and 02. Their
simultaneous flip is not the complete closed cocycle representing a
magnetic tube twist. If the actual sector change flips only one of the
two faces, the unpaired discrepancy must be retained.

The distinction has an exact large-beta counterexample. At the balanced
skeleton H_L=5 beta e0, H_R=-5 beta e0, H_C=4 beta e0, J_L=J_R=beta,
the double-flip ratio is identically one. For a single left-edge flip,
the plus maximum exponent divided by beta is 14, while the single-flip
maximum is 12. They follow by maximizing, for x in [-1,1],

    4x+sqrt(26+10x)+sqrt(26-10x),
    4x+2 sqrt(26-10x),

respectively; both maxima occur at x=1. Compact Laplace bounds therefore
give log ratio / beta ->2 for that one-edge comparison. A zero local
double-flip cost cannot be relabeled a zero magnetic-sector cost.

There is also no uniform high-beta bound even for the double flip over
all skeletons. At the identity skeleton both leaf fields are +5 beta e0
and the central field is +4 beta e0. The plus/minus maximal exponents are
16 beta and 12 beta, so log ratio / beta ->4 and |B|->1. CE4 correctly
allows delta=2 and a cost 4 beta there.

## 6. An actual balanced Wilson skeleton and paid neighborhood

On the 4^4 geometry, the 16-by-38 incidence matrix of affected faces on
retained links has exact binary rank 16. Thus any sixteen prescribed
center signs on these faces can be realized by retained links in {+I,-I}.
Set the five right-leaf-only face signs to -1 and the other eleven to +1.
One explicit solution, with every other retained link +I, sets these
five directed links to -I:

    ((1,0,1,0),3), ((1,0,1,3),3), ((1,1,0,0),2),
    ((1,3,1,0),1), ((2,0,0,0),2).

The actual transported fields are exactly

    H_L=5 beta e0, H_R=-5 beta e0, H_C=4 beta e0,

and both path couplings have J=beta. This is a realized original-Wilson
conditional zero-imbalance configuration, not an assumed free choice of
unconstrained staple vectors.

Let Y0 be these 38 retained read links and require each link to lie in a
quaternion chord ball of radius eta<=1 around the displayed center value.
Changing a product of three retained unit quaternions changes a staple
by at most 3 eta. Each leaf has five such staples. Each shared-face
orthogonal matrix uses two retained links and changes in norm by at most
2 eta. Transporting the leaf fields consequently gives

    ||H_L-5 beta e0||<=25 beta eta,
    ||H_R+5 beta e0||<=25 beta eta.

By CE1,

    |log Z_+-log Z_-|<=100 beta eta,
    |B|<=tanh(50 beta eta).                             (CE8)

This does not require normalized field directions or a nonzero central
field. For a chosen cost epsilon, take
eta=min(1,epsilon/(100 beta)); when beta=0 the imbalance vanishes directly.

### Probability under the actual positive law

No Haar law for the field directions is assumed. A ball of geodesic
radius eta lies inside the chord ball of radius eta. For eta<=1 its
normalized S^3 Haar mass is at least eta^3/(6 pi)>=eta^3/24.

Exactly P=140 original faces touch the 38 retained read links on the
verified 4^4 lattice. For any two assignments of these links, holding
all other fine variables and twist labels fixed, their log Wilson
weights differ by at most 2 beta P. The same bound survives positive
integration of private variables and any common averaging of twist
labels. Hence the actual conditional probability of the good ball obeys

    Pr_actual(G_eta | outside Y0)
        >= exp(-280 beta) (eta^3/24)^38.                (CE9)

This is a finite-energy comparison relative to product Haar coordinates,
not a replacement of the actual conditional law by Haar. For other
geometries recompute P or use P<=6|Y0| when the same footprint has been
verified. With fixed external center labels one can solve the same
full-rank system for the desired corrected signs before defining the
ball; conditioning on those labels and then averaging is legitimate.

CE9 is positive and local, but its exp(-280 beta) and shrinking-ball
costs are explicit. It does **not** give a useful beta-independent good
probability along the weak-coupling continuum trajectory. It establishes
existence and finite-energy accessibility of the exact collective
cancellation region, while exposing the missing typicality estimate.

## 7. What can legitimately enter the multi-tube identity

For the actual CB-1 decomposition keep the exact common skeleton law Q:

    b=E_Q product_k b_k(Y),
    b_k=(Z_k(0|Y)-Z_k(1|Y))/(Z_k(0|Y)+Z_k(1|Y)).

If an explicitly specified measure-preserving map on the **entire tube's
private variables** represents its actual sector exchange, with full
Wilson cost epsilon_k(Y) computed using CE1/CE4 plus every closing and
multilinear term, then

    |b_k(Y)|<=tanh(epsilon_k(Y)/2),
    |b|<=E_Q product_k tanh(epsilon_k(Y)/2).             (CE10)

The existence of this correctly marked tube map is an independent input.
The 16-face local good event in section 6 does not by itself establish a
good event for b_k of a wrapped tube. In particular, its local read
support cannot be substituted for the whole tube's required footprint.

When such actual tube maps have been established and |b_k|<=rho<1 on
events G_k, no skeleton independence is needed for the good-count bound

    |b|<=Pr_Q(number of good tubes <s)+rho^s.

A stronger valid conditional hypothesis is

    Pr_Q(G_k | previously revealed good-event information)>=p_k.

Then tower conditioning gives

    |b|<=product_k [1-p_k(1-rho)].                      (CE11)

Uniform finite-energy probabilities can justify that conditional
hypothesis for disjoint **full** read footprints, if the tube good events
and all sector-changing costs have first been proved. Correlations
through the common skeleton may be arbitrarily strong; neither marginal
probabilities nor independently normalized sector samples suffice.

CE10/CE11 are the legal interface, not a claim that the local path has
already supplied its tube-sector premise. The remaining task is an
actual wrapped-tube frame/holonomy and full-action construction with a
typicality cost that remains affordable at the chosen physical scale.

## 8. Executed checks and current conclusion

`collective_frame_checks.py` and `COLLECTIVE-FRAME-CHECKS.json` contain:

- exact GF(2) rank 16 and the explicit retained-center witness;
- exact face/edge enumeration: 16 affected faces, 38 retained links,
  140 faces entering the finite-energy read cost;
- 96 direct original-Wilson action/reduced-path comparisons on 24
  arbitrary retained configurations, maximum discrepancy 1.78e-15;
- 262 orthogonal-frame cases including degeneracies, and 2,096 pointwise
  transformed-action comparisons; no bound violation;
- closing-edge transpose identity checks and exact rational holonomy
  data g=32/25, residual norm=8/5.

The GF(2), combinatorial and rational data are exact. The quaternion and
O(4) random tests are floating algebra diagnostics, not interval
certificates or samples from the actual Wilson skeleton distribution.
The proofs above do not rely on those floating tests. The surgery
subagent independently checked CE3--CE5, including the J_L J_R>=0
restriction and the closing-edge transpose.

The concrete advance is a nontrivial collective relative comparison
with large common fields canceled before estimation, a realized Wilson
good skeleton, and an explicit full-support price. The cycle calculation
and the single-flip counterexample prevent it from being mistaken for a
completed magnetic-sector or weak-coupling estimate.
