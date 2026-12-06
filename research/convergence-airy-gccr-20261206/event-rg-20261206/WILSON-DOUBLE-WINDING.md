# Wilson double-winding cancellation: formal Haar coefficients and a non-Abelian sharpness witness

Independent derivation and executed controls, 2026-12-06. Main scope is the original normalized-Haar
SU(2) Wilson law with a single **spatial** 23 twist and ordinary periodic
Euclidean time. No sum over temporal twists has been interchanged with a
logarithm. No weak-coupling RG estimate or physical mass gap is claimed.

## 1. Exact object and finite-order theorem

Let Lambda_N be the cellular four-torus with positive integer periods
N=(N0,N1,N2,N3), all at least two. Preserve distinct positive-direction
parallel links when a period is two. For each positively oriented face p,
let w_p=Tr(U_p)/2. Let t23 be the binary cocycle supported on the 23 faces
at one fixed pair (x2,x3), with arbitrary x0,x1. Define

    Z_(m,N)(g)= integral product_e dHaar(U_e)
                exp[sum_p g_p (-1)^(m t23(p)) w_p],
    F_N(g)=log Z_(0,N)(g)-log Z_(1,N)(g).

The logarithms are the formal branches with log Z(0)=0. The time double
cover has periods 2N=(2N0,N1,N2,N3), and uses the pullback of every g_p
and of t23. Put

    V_N(g)=2 F_N(g)-F_(2N)(pi^*g).

Every monomial of total degree less than

    q = N2*N3 + 2N0

has zero coefficient in V_N. Thus, on the isotropic diagonal g_p=beta,

    V_N(beta)=O(beta^q)

as a formal series and as a finite-volume analytic germ. This is a lower
bound on the first possible degree, not a claim that its isotropic
coefficient at degree q is nonzero.

### Proof, with the cover matching stated explicitly

The coefficient of an ordered n-tuple of faces in log Z is its normalized
Haar joint cumulant divided by n!. If the link-dependency graph of the
tuple is disconnected, the cumulant vanishes. Repeated occurrences retain
their labels and multiplicities throughout.

Flipping one underlying link U_e to -U_e leaves Haar invariant and flips
each face occurrence using that link an odd number of times. Cumulant
multilinearity therefore forces every link to have even total occurrence
parity. The parity two-chain of the tuple is closed. The m difference
further selects odd pairing with t23. Projection onto the 23 torus shows
that at least A=N2*N3 occurrences of faces of type 23 are necessary.

For a base tuple let S denote its full cellular support, including edges
and vertices. Call S time-good if the time-double-cover monodromy is zero
on every loop of S; equivalently pi^{-1}(S) is two disjoint copies of S.
A link-connected time-good tuple has exactly two consistent lifts. Both
preserve face multiplicities, all shared link variables, orientations,
and normalized Haar moments, hence its cumulant. The spatial sign is also
unchanged because the twist is pulled back.

Conversely, a link-connected tuple on the double cover whose projected
support S is time-good must lie wholly in one of those two copies. Thus
the pairing is bijective. It accounts for every good contribution and
cancels it between 2 F_N and F_(2N). In particular, collisions caused by
periodizing a connected cover tuple are not silently matched: any such
collision necessarily lies in a projected support with odd monodromy.

Every unmatched tuple consequently has projected support containing an
odd time-winding loop. It uses a temporal edge in each base time slab,
so at least one temporal face occurrence is present in every such slab.
For each fixed slab, the temporal-face occurrences form a multigraph on
the spatial vertices: a 0i face joins the two temporal links at spatial
positions x and x+i. Haar center parity gives even degree at every such
vertex. Since spatial periods are at least two, there are no self-loops;
a nonempty even-degree multigraph has at least two edge occurrences.
There are therefore at least 2N0 temporal-face occurrences.

For a cover tuple, use its projected occurrence multiset. Its edge
parities are still even, because the two lifted link parities are both
even and add modulo two. The same slab estimate applies. Magnetic parity
is also preserved under projection. Temporal faces and 23 faces are
disjoint types, giving total degree at least A+2N0 in both parts of the
unmatched sum. This proves the finite-order statement.

## 2. A sharp multivariate SU(2) coefficient

This section has received a separate analytic review of its cylinder,
cumulant and cover-parity steps. It does not assert noncancellation after
summing all monomials on the isotropic line.

Choose the complete spatial torus

    S = {all 23 faces at x0=0, x1=0},  |S|=A=N2*N3,

and the complete temporal torus

    R = {all 02 faces at x1=0, x3=0},  |R|=B=N0*N2.

They share exactly the primitive positive x2 cycle

    C={x0=x1=x3=0},

and no other links. All other plaquette couplings are zero. For each base
face in S union R retain an independent formal coupling g_p; its two
cover preimages carry that same coupling. Consider the squarefree monomial

    M = product_(p in S union R) g_p.

### Conditional torus integral

Let H be the holonomy along C and chi=chi_(1/2)=Tr in dimension two.
Keeping all C links fixed and integrating the other links of either
torus gives exactly

    integral_(edges(S) minus C) product_(p in S) w_p = 4^(-A) chi(H)^2,
    integral_(edges(R) minus C) product_(p in R) w_p = 4^(-B) chi(H)^2.

To verify the normalization, cut the torus along C into a cylinder and
merge fundamental face characters using

    integral chi(AU) chi(U^(-1)B) dU = chi(AB)/2.

The final one-face torus identity is

    integral [chi(H K H^(-1) K^(-1))/2] dK = chi(H)^2/4.

Each additional normalized fundamental face supplies a factor 1/4.
This can also be carried out by a maximal-tree gauge integration; all
Haar factors are normalized and no gauge-volume multiplier is inserted.

The two off-C edge sets are independent conditional on C. Their common
holonomy H is Haar distributed. Fundamental SU(2) characters satisfy

    integral chi(H)^2 dH = 1,
    integral chi(H)^4 dH = 2,

the second identity following from chi_(1/2)^2=chi_0+chi_1. Consequently

    E product_S w_p = 4^(-A),
    E product_R w_p = 4^(-B),
    E product_(S union R) w_p = 2*4^(-A-B).

### Why the full joint cumulant is this covariance

Remove the shared cycle C from the dual adjacency test on either sheet.
The faces of each cut cylinder remain connected via non-C edges, and a
non-C edge is incident to precisely two faces of its own sheet. The
center-closed subsets of S union R are therefore exactly

    empty, S, R, S union R.

Haar center selection kills every other proper moment block. In the
partition formula for the joint cumulant, the only surviving proper
partition is {S,R}, with coefficient -1. Hence

    kappa_Haar(w_p : p in S union R) = 4^(-A-B) > 0.

The spatial magnetic parity of S union R is odd. Thus the coefficient
of M in F_N is twice that number.

### Why the squarefree coefficient has no cover counterpart

In the pullback-coupling cover expansion, the coefficient of M chooses
exactly one of the two preimages of every base face. Center closure along
non-C edges forces all faces in each cut cylinder to lift consistently.
The spatial S cylinder has both boundary circles on the same time sheet.
The temporal R cylinder has one boundary circle on each of the two time
sheets, because it traverses N0 time steps.

The two boundary contributions of S have even center parity on their
chosen C sheet. R leaves one boundary contribution on each C sheet.
Thus no choice of lifts has even center parity on every C link. For each
assignment there is a link with odd TOTAL occurrence count. Flipping that
link and using joint-cumulant multilinearity gives kappa=-kappa, hence
zero. Equivalently every moment partition contains an odd-parity block.
This step does not infer a vanishing cumulant merely from a vanishing full
moment. It uses the stronger actual odd-link selection rule.

It follows that

    [M] V_N = 4 * 4^(-A-B) = 4^(1-A-B).

With N2=2, B=2N0 and this realizes total degree A+2N0. For the minimal
N0=N2=N3=2 case, A=B=4 and the coefficient is 1/16384.

### Abelian and degenerate-cell controls

For the same Z2 gauge geometry, the fundamental character obeys chi^2=1.
The conditional sheet amplitudes are constant and the corresponding
joint cumulant is zero, despite magnetic winding, temporal winding and
link connectivity. Thus these topological conditions are necessary
selection rules, not a sufficient nonzero-Ursell criterion. They must
not be used to assert a positive isotropic coefficient.

The assumption N_i>=2 matters. If N2=1, a temporal face's two temporal
links coincide and the slab multigraph can have a self-loop. The same
two-torus construction has B=N0 and, by the same character argument,
a nonzero degree A+N0 mixed coefficient. The A+2N0 theorem must therefore
not be extended to cell-aliased or one-site spatial periods.

## 3. Convergent marked-polymer interface

This is a conditional theorem for an actual connected expansion, not an
assumption that every proposed RG truncation has such an expansion.

Suppose, for the four partition functions being compared, there are
absolutely convergent connected expansions

    log Z_(m,N)=sum_(Gamma in C_N) a_(m,N)(Gamma),
    log Z_(m,2N)=sum_(Gamma in C_2N) a_(m,2N)(Gamma).

Retain complete read supports, including those used by constraints,
normalizations, large-field terms and every inserted local integration.
Assume the good-support double-cover correspondence from section 1
holds for the labels AND their actual weights. In particular a good
base cluster has two cover lifts with the same weights in both magnetic
sectors, and every good projected cover cluster arises this way. Denote

    d_N(Gamma)=a_(0,N)(Gamma)-a_(1,N)(Gamma).

Let B_N consist of the base clusters whose supports have odd time
monodromy. Let B_2N consist of the cover clusters whose PROJECTED supports
have odd monodromy. They are different tests; the latter includes
periodization collisions and half-cover excursions. Exact cancellation
before taking absolute values gives

    V_N = 2 sum_(Gamma in B_N) d_N(Gamma)
             - sum_(Gamma in B_2N) d_2N(Gamma).                 (DW-C)

If the expansion is also resolved into binary magnetic charges,

    a_(m,N)(Gamma)=(-1)^(m q_Gamma) a_N(Gamma),

then q_Gamma=0 terms cancel and the right side becomes

    V_N = 4 sum_(B_N, q_Gamma=1) a_N(Gamma)
             - 2 sum_(B_2N, q_Gamma=1) a_2N(Gamma).            (DW-M)

For a general activity containing several magnetic characters, first
take its odd Fourier part; do not assign it an unsupported single charge.
The direct bound is consequently

    |V_N| <= 4 sum_(B_N, odd) |a_N(Gamma)|
                  + 2 sum_(B_2N, odd) |a_2N(Gamma)|.           (DW-tail)

The formula removes non-magnetic terms and time-good terms before
absolute estimates. It is stronger than separately bounding four
extensive errors, but the remaining marked tail must still be bounded.

### One explicit sufficient marked-tail budget

When the activity bookkeeping retains an elementary face-occurrence
ledger with the same center-closure and support conditions as section 1,
let M23(Gamma) and Mtime(Gamma) count its 23 and temporal occurrences.
Every surviving term then obeys M23>=A, Mtime>=2N0. If eta,nu>0 and the
actual per-root budgets satisfy, on both boxes,

    sup_(p in magnetic stack)
      sum_(Gamma whose support contains p)
        |a_N(Gamma)| exp[eta M23(Gamma)+nu Mtime(Gamma)] <= K_N,

and analogously K_2N on the double cover, the stack root count gives

    |V_N| <= 4 N0*N1 (K_N+K_2N) exp[-eta A-2nu N0].           (DW-budget)

Uniform K gives the simpler prefactor 8 N0*N1 K. The same projected
time-slab lower bound is used in the cover term. One must not replace it
by a full-2N0 winding assumption and silently gain another factor two.

For a coarse RG polymer, support size or number of polymers need not
equal elementary face-occurrence cost. In that situation use DW-tail or
state and prove a replacement cost lemma. A long interaction can carry
both marks inside one object; a local cluster index alone does not pay
either geometric price. Absolute summability without the marked weights
does not produce the displayed area/time exponent.

## 4. Honest small-beta analyticity for the actual Wilson law

No RG approximation is needed for this separate statement. On a finite
Wilson box, put

    f_(p,m)=exp[beta (-1)^(m t23(p)) w_p]-1,
    s_r=exp(r)-1.

Expand product_p(1+f_(p,m)). Every face subset decomposes into components
in the graph of faces sharing links, and Haar independence factors the
integrals over those components. Hence this is exactly a hard-core gas
of nonempty connected face sets gamma with activity

    z_m(gamma)=E_Haar product_(p in gamma) f_(p,m),
    |z_m(gamma)|<=s_r^|gamma|,             |beta|<=r.

Two polymers are incompatible when their face sets overlap or are
adjacent in that graph. Its degree is at most 20. The inherited
rooted-animal count, number at size n <=80^(n-1), gives, with v_r=e s_r,

    sum_(gamma containing a fixed face p) |z_m(gamma)| e^|gamma|
       <= v_r/(1-80v_r)=Q_r.

A polymer gamma0 has a closed face-neighborhood of size at most
21|gamma0|. Thus

    sum_(gamma incompatible gamma0) |z_m(gamma)| e^|gamma|
       <=21 Q_r |gamma0| <= |gamma0|

whenever v_r<=1/101. This is the Kotecky-Preiss condition with
a(gamma)=|gamma|. It gives a nonzero, geometry-independent disk

    |beta| < r0,     r0=log(1+1/(101 e)).                     (DW-radius)

Within that disk the actual Z_m is nonzero and its normalized log has
an absolutely convergent connected polymer expansion. The standard
pinned derivative estimate is |z_gamma| Pi_gamma<=|z_gamma|e^|gamma|;
therefore the absolute sum of clusters whose union contains a fixed
face p is at most Q_r. A cluster whose union misses the magnetic stack
has identical weights for m=0 and m=1. With R=N0*N1 this gives

    |F_N(beta)|<=2 R Q_r,
    |V_N(beta)|<=8 R Q_r,                         |beta|<=r<r0.

Section 1 says the analytic function V_N has a zero of order at least
q=A+2N0 at the origin. Applying the maximum-modulus principle to
V_N(beta)/beta^q yields the fully explicit actual-Wilson bound

    |V_N(beta)| <= 8 N0*N1 Q_r (|beta|/r)^(A+2N0),
                         |beta|<=r<r0.                     (DW-Wilson)

The face-root prefactor, instead of a total-volume pressure bound, comes
from keeping the twist mark when invoking the pinned cluster estimate.
This remains a small-beta / strong-coupling bound. It does not say that
the asymptotically free bare theory or its actual coarse action lies in
this disk.

An exact rational calibration avoids evaluating the exponential. Take
r=1/1000 and |beta|<=1/2000. Since e<3 and e^r-1<=r/(1-r),

    v_r < 1/333 < 1/101,       Q_r < 1/253.

Hence

    |V_N(beta)| <= (8 N0*N1/253) 2^(-A-2N0).

For the 4^3 times 12 box, q=40 and R=48, giving the rational upper bound
3/(253*2^33). For 6^3 times 18, q=72 and R=108, it is
27/(253*2^67). These calibrate the derived strong-coupling estimate;
they are not computations at the physical bare beta=2.2--2.8 window.

Primary-source theorem checked: R. Fernandez and A. Procacci,
"Cluster expansion for abstract polymer models. New bounds from an old
approach", arXiv:math-ph/0605041v2,
https://arxiv.org/pdf/math-ph/0605041, section 2, equations (2.7),
(2.12)--(2.15). The criterion and pinned bound are the standard
Kotecky-Preiss input; the Wilson polymer reduction, explicit 101 budget,
stack root count and mixed-order bound above are derived here. Original
Kotecky-Preiss reference: Commun. Math. Phys. 103 (1986), 491--498,
https://doi.org/10.1007/BF01211762.

## 5. Exact controls and evidence status

Executed `python -I -B wilson_double_winding_checks.py` using integer
bitsets, exact GF(2) operations, exact Fraction series arithmetic and
the integer SU(2) representation ring. Output:
`WILSON-DOUBLE-WINDING-CHECKS.json`.

The Z2 control uses the finite three-dimensional torus with coordinates
(time,x2,x3). It is not an SU(2) partition-function calculation. Enumerated
all 1,024 closed face subsets on (2,2,2) and all 262,144 on (4,2,2),
retaining the distinct period-two parallel links. The normalized high
temperature polynomial is the exact sum of closed surfaces weighted by
q^area and their twist parity, q=tanh(beta). Logarithms and composition
with tanh(beta) were computed through degree 16 using rational arithmetic.
The actual mixed result begins

    V_Z2(q)=32 q^8+256 q^10-240 q^12-1728 q^14-13408 q^16+O(q^18),
    V_Z2(beta)=32 beta^8+(512/3) beta^10
                    -(43184/45) beta^12+O(beta^14).

Thus every coefficient below A+2N0=8 vanishes in this control, and the
overall order can be attained even by an Abelian model. The universal
order-selection theorem is NOT a non-Abelian mass-gap discriminator.

The separate SU(2) sharpness geometry has A=B=4. Its center-closed subsets
are exactly empty, S, R, union. Exhaustive enumeration of all 256 choices
of cover preimages finds no center-closed assignment. The SU(2) character
ring gives integral chi^2=1 and integral chi^4=2, so the independently
derived cylinder identities give kappa=1/65536 and mixed coefficient
1/16384. For the identical chosen monomial the Z2 cumulant is zero.

For the deliberately excluded period-one geometry (N0,N2,N3)=(2,1,2),
all 16 cover assignments also fail closure, while the SU(2) construction
gives a nonzero degree-four mixed coefficient 1/64. Here A+2N0=6 would be
false: the slab self-loop exclusion is an essential hypothesis.

The finite support calculations embed in the four-dimensional Wilson
model by fixing x1 and setting other plaquette couplings to zero. They
certify a particular multivariate coefficient, not a nonzero isotropic
SU(2) coefficient after summing all same-degree monomials.

Separate analytic review by the surgery subagent checked the cylinder
normalization, the exhaustive moment-partition argument, and the cover
odd-link cumulant selection. No Monte Carlo, fitted coupling, or Lean
verification is claimed.

## 6. Event result and the actual remaining RG input

The trigger was the inability to pay four extensive free-energy errors
separately. HARMONIC-RG-DISTILLATION.md section 5 supplies the public-method
transplant principle: match the same lifted coefficients, take spatial
and temporal differences before absolute values, and reserve cost only
for jointly marked contributions. The present event moves that operation
from a fast Gaussian determinant to the original Wilson-Haar connected
coefficients and to a precise conditional interacting-polymer interface.

The genuinely new paid output is an exact order threshold and its
explicit non-Abelian multivariate example. The classical KP theorem
also supplies an honest uniform analytic disk for the original Wilson
law; it does not bridge to weak coupling.

The remaining physical RG obligations are:

1. Produce the actual common connected expansion with matching local
   weights under the time cover, retaining gauge constraints, retained
   fields, normalization scalars and all magnetic/temporal labels.
2. Give each sector-sensitive term its real charge/filling or equivalent
   transport record. A global twist scalar is a marked term; it may not
   be hidden inside a common bulk normalization.
3. Bound the double-marked connected tail under the actual small-field
   and large-field construction. Good-point covariance estimates alone
   do not control nonlinear activities or joint large-field costs.
4. If summing temporal twists for neutral projection, derive the correct
   sector-valued cover/gluing identity. Log of a temporal-twist average
   is not the average of the separate logs, and the simple theorem above
   does not replace that step.

For example, an erased sector scalar could give Z0(T)=1 and Z1(T)=e^(-c)
at both periods. Then F(T)=c and V(T)=c even though an incorrectly
unmarked local ledger would be empty. Conversely, cover-compatible local
normalizations proportional to the time length do cancel. These are
distinct normalization facts.

No conditional marked-tail estimate here imports a physical infrared
mass into the fast operator or identifies an auxiliary Gaussian sign
with a temporal electric-center projection. The quantitative RG bridge,
neutral thermal purity, charged-sector control and spatial extension
remain independent open inputs.
