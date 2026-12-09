# MR3 — Physical pin evaluation pays for cycles, not forest coordinates

Status: **PROVED-DRAFT**. Actual finite SU(2) Wilson transfer, exact Gauss
space, fixed static magnetic background. The heat-tail input and its
Perron normalization are those of ETD34 PT3/PT6. The new result replaces
the number of pinned edges in the smoothing exponent by their cycle rank.
It does not estimate the remaining magnetic normalization uniformly.

## 1. Exact partial forest reduction

Let Gamma=(V,E) be the original finite spatial graph and
H_G=L2(SU(2)^E)^gauge with probability Haar. Let W be the set of edges
to be pinned to I. In the edge subgraph (V_W,W), choose one root per
connected component and a maximal forest T. Put

    C=W\T,   b=|C|=|W|-|V_W|+number_of_components(V_W,W).

The empty graph has b=0. Tree paths define unique vertex gauge elements
that set every edge of T to I, with the root elements fixed to I. On
all remaining edges the new coordinates are left/right translates of
the old edge coordinates by products of tree variables.

This is an exact Haar change of variables: retain the original tree
coordinates, and at fixed tree coordinates translate each non-tree
coordinate independently. Inversion for an oppositely oriented edge
also preserves Haar. A gauge-invariant f becomes independent of the
tree coordinates. Therefore on continuous gauge-invariant functions,

    ||f||_(L2(SU2^E))^2
      =||f(I_T,.)||_(L2(SU2^(E\T)))^2.              (MR3.1)

The map J_T:f -> f(I_T,.) extends to a unitary from H_G onto the
subspace H_red invariant under the residual one-root gauge action in
each contracted tree component and the untouched gauge vertices.
It is not an assertion that bare point evaluation is bounded on the
unprojected L2 space. Its inverse reconstructs the gauge-invariant
function by the same tree paths.

## 2. Central convolution commutes with this reduction on C

Write K=product_(e in E) K_e, where K_e is the normalized one-link
Wilson convolution. Its multipliers are c_n=I_(n+1)(beta)/I_1(beta),
with c_0=1 and 0<c_n<=1 for beta>0. Every K_e is a positive contraction
and commutes with the vertex gauge action. The central fractional
operators K_e^(theta/2), theta>0, have the same properties.

For e outside T, the forest change translates U_e by factors depending
only on the T variables. Central convolution commutes with both fixed
left and right translations. Consequently

    J_T K_C^(theta/2) = Ktilde_C^(theta/2) J_T,       (MR3.2)

where Ktilde_C is the independent product convolution in the reduced
C coordinates. The other edge operators can become nonlocal after
reduction; we only use that their product remains a contraction.

On finite Peter--Weyl sums in the physical space, factor

    R_W K^(theta/2) G
      =R_C Ktilde_C^(theta/2) J_T K_(E\C)^(theta/2) G.

The final three factors have norm at most1. The first two are ordinary
independent smoothed evaluations at the b remaining C coordinates.
The inherited one-link evaluation calculation is

    H_theta=sum_(n>=0) (n+1)^2*c_n^theta < infinity.

It now gives the actual physical bound

    ||R_W K^(theta/2) G||^2 <= H_theta^b.            (MR3.3)

This extends the restricted map uniquely by continuity. No pointwise
positivity of a fractional kinetic kernel is required. When b=0 the
right side is1 for every theta, and unsmoothed forest restriction is
already the isometry (MR3.1).

## 3. Return to the actual pinned transfer tail

Use the original positive physical transfer A=M G K M with
M=sqrt(B), and let P_J be the inherited all-edge representation cutoff.
It commutes with G and K. Suppose the actual Gauss high-mode kinetic
bound is

    ||G(1-P_J)K||<=t_J,   0<t_J<=1.

For 0<theta<=1, write D_theta=G(1-P_J)K^(1-theta).
Then 0<=D_theta<=t_J^(1-theta) I, and the continuous pinned kernel
remainder is

    A_pin-A_pin,J
      =M_pin [R_W K^(theta/2)G] D_theta
             [R_W K^(theta/2)G]* M_pin.

Thus, with the actual B_max,pin=sup B(I_W,.),

    ||A_pin-A_pin,J||
      <= B_max,pin * t_J^(1-theta) * H_theta^b.      (MR3.4)

All magnetic factors remain. PT6's |W| exponent has become b. A lower
bound on the actual pinned Perron root must still be used in any
relative spectral certificate. Replacing it by a reference root would
undo the actual-law statement.

For b>0 and T_J=-log(t_J)>3b, the inherited bound
H_theta<=2/[theta^3*(1-c_1)^3], optimized at theta=3b/T_J, gives

    ||A_pin-A_pin,J|| <= B_max,pin*t_J
        *[2/(1-c_1)^3]^b*[e*T_J/(3b)]^(3b).         (MR3.5)

For b=0 use the exact unsmoothed forest unitary instead:

    ||A_pin-A_pin,J||<=B_max,pin*t_J.               (MR3.6)

This is a geometric improvement of a sufficient tail budget. It neither
removes B_max,pin nor asserts that b remains bounded under refinement.

## 4. Forest pins preserve the complete physical spectrum

If W=T is a forest, the separately gauge-invariant continuous kernel
A(I_T,z;I_T,z') is precisely the integral kernel of J_T A J_T* on H_red.
This follows by Haar disintegration in the second argument; separate
gauge invariance follows from the exact G in A and the gauge-invariant
magnetic multiplier. On the full reduced Haar space its orthogonal
residual-gauge complement is null. Therefore its nonzero spectrum,
including multiplicities and the true Perron root, equals the unpinned
physical spectrum exactly. The same statement applies to the inherited
positive finite kinetic cut.

The center group acts after conjugating by J_T. A forest crossing a
chosen coordinate seam need not remain invariant under the raw seam
flip, but the correctly compensated action still exists. For a W
containing cycles the domain question is separate; MR4 investigates it.

No microscopic coordinate is declared a physical contraction just
because it has been gauge fixed. Forest reduction removes redundant
coordinates while retaining the full physical Hilbert space.

## 5. Sharpness controls and limitations

On a graph consisting of a single cycle of length ell with all edges
pinned, b=1. Its physical basis is chi_n(holonomy), its kinetic multiplier
is c_n^ell, and the exact squared smoothed-evaluation norm is

    sum_(n>=0) (n+1)^2*c_n^(ell*theta).

This is <=H_theta and strictly smaller for ell>1 at beta>0. Hence b is
a robust upper price, not an assertion of exact norm or of missing
non-Abelian intertwiner effects on more general graphs. It improves
the inherited H_theta^ell overcount without discarding the cycle.

The same proof applies to compact groups with a summable diagonal
fractional convolution kernel. Its existence alone cannot distinguish
SU(2) confinement from U(1) Coulomb behavior. It addresses pin-domain
certification, not the physical mass mechanism.

## 6. Primary source and adaptation

Laurent Freidel and Etera R. Livine, *Spin Networks for Non-Compact
Groups*, arXiv:hep-th/0205268v2, 24 June2002. The original PDF was read:
section2.1, equations(2.1)--(2.8), including the tree construction and
residual action; section4.3, Proposition5 and Theorem3 with their complete
proofs, printed pp.19--21, including Haar-preserving elementary tree
moves. The arXiv unversioned URL returned the v2 identifier; the explicit
v2 URL temporarily failed. No noncompact disintegration theorem is used.

https://arxiv.org/pdf/hep-th/0205268

The imported mechanism is exact tree gauge coordinates and invariance
under left/right multiplication and inversion. The partial-forest
isometry, physical C-only smoothing factorization, cycle-rank price and
unchanged forest-pinned spectrum are proved above for compact SU(2).
Generic tree/chord coordinates and PT6's unprojected restriction bound
are inherited at zero novelty credit.
