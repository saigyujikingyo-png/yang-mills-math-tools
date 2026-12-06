# Deterministic holonomy and adjoint-dephasing lemmas for H2

2026-12-06. These are elementary finite-graph deductions. They require neither
a Wilson measure estimate nor an assumed physical mass gap. The accompanying
exact-arithmetic script checks a nontrivial cube instance and simple sharp
controls; the proofs below are the reason the statements hold generally.

## Lemma H2-L1: an explicit holonomy-anchor lower bound

Let a finite connected graph have N vertices, an orientation of each edge,
and orthogonal transport matrices R_e in SO(3). Define

    E(phi)=sum_e |phi_x-R_e phi_y|^2,
    Delta_R=D_R^* D_R.

Choose a root o and spanning tree T. A vertex gauge change makes all tree
transports identity. Let P_v be the tree path from o to v, with length d_v.
Each chord c=(x,y) then carries its based loop transport H_c in SO(3).
One may use all chords or any selected subset C. Put

    B=sum_(c in C) (I-H_c)^T (I-H_c),
    kappa=lambda_min(B).

For a tree edge e define

    C_tree=max_(e in T) sum_(v:e in P_v) d_v.

Set C_tree=0 if the tree has no edges.

For each selected chord c, let its based closed walk be P_x, then c, then
the reverse of P_y; write l_c=d_x+1+d_y and m_(e,c) for the number of times
edge e occurs in that walk, counting both orientations. Define

    C_loop=max_(e in E) sum_(c in C) l_c m_(e,c).

If kappa>0, then

    lambda_min(Delta_R)
      >= 1/[2 C_tree + 2 N C_loop/kappa].                    (L1)

A slightly stronger but less rational-looking bound replaces the denominator
by `[sqrt(C_tree)+sqrt(N C_loop/kappa)]^2`.

### Proof

In tree gauge write `v=phi_o`, `eta_x=phi_x-v`. Telescoping along the tree
and Cauchy--Schwarz give

    sum_x |eta_x|^2 <= C_tree E_T(phi) <= C_tree E(phi).

The chord identity

    (I-H_c)v=(phi_x-H_c phi_y)-eta_x+H_c eta_y

expresses its left side as a sum of l_c orthogonally transported edge errors
along the based closed walk. Hence

    |(I-H_c)v|^2
       <= l_c sum_(e in walk_c, with multiplicity) |D_R phi |_e|^2.

Summing c gives `kappa |v|^2 <= C_loop E(phi)`. Finally

    sum_x |phi_x|^2 <= 2N|v|^2+2sum_x|eta_x|^2
                    <= [2N C_loop/kappa+2C_tree]E(phi).

The triangle inequality in the product vertex norm gives the stronger
version. All constants are explicit finite combinatorial quantities.

The condition kappa>0 is exactly that the selected based holonomies have no
common fixed color vector. It is the absence of a continuous stabilizer for
that selected holonomy family, not a statement about the physical transfer.

### SU(2) pair specialization

For fundamental holonomies

    g_i=cos(theta_i) I+i sin(theta_i) n_i.sigma,
    w_i=4 sin(theta_i)^2,

their adjoint transports satisfy

    (I-Ad g_i)^T(I-Ad g_i)=w_i(I-n_i n_i^T).

For two noncentral holonomies, with c=n_1.n_2, the smaller anchor eigenvalue is

    kappa=[w_1+w_2-sqrt((w_1-w_2)^2+4w_1w_2 c^2)]/2.        (L2)

It is positive precisely when both w_i>0 and the two axes are not parallel.
Define the gauge-invariant fundamental commutator defect

    C=1-(1/2) Re Tr(g_1 g_2 g_1^-1 g_2^-1)
     =2 sin(theta_1)^2 sin(theta_2)^2 (1-c^2).

Then

    kappa >= 8C/(w_1+w_2) >= C,                              (L3)

when the denominator is positive. Indeed the two in-plane eigenvalues have
product `w_1 w_2(1-c^2)=8C` and sum `w_1+w_2<=8`; the third eigenvalue is
`w_1+w_2`. Formula (L3) is a concrete version of a commutator-to-adjoint
coercivity estimate. It includes the graph factor in (L1); it gives no
uniform lower bound on its distribution under Wilson or source-tilted laws.

### Explicit volume obstruction

On an open three-dimensional L-by-L-by-L cubic graph, choose a spanning tree
and put `g_1=i sigma_1`, `g_2=i sigma_2` on two independent chords; put identity
on every other edge. The selected anchor is `B=diag(4,4,8)`, so kappa=4 for
every L. The connection is irreducible.

The constant trial field `phi_x=(1,0,0)` has energy 4 and squared norm L^3.
Consequently

    0<lambda_min(Delta_R)<=4/L^3.                            (L4)

A fixed noncommuting local anchor therefore does not give a volume-uniform
adjoint Laplacian lower bound. Its curvature must be present in a quantitatively
distributed way, or low-energy regions must be controlled by another estimate.

## Lemma H2-L2: exact adjoint path-dephasing identity

Let R_1,...,R_m be orthogonal transports between the same two endpoints and
`Abar=m^-1 sum_i R_i`. Define

    B_pair=sum_(i<j) (R_i-R_j)^T(R_i-R_j).

Then exactly

    I-Abar^T Abar=B_pair/m^2,
    1-||Abar||_op^2=lambda_min(B_pair)/m^2.                  (L5)

Proof: expand the pairwise square sum, using `R_i^T R_i=I`. Its quadratic
form is the usual variance identity for the vectors `R_i v`.

Thus strict contraction holds precisely when no nonzero v is transported to
the same vector by every path, equivalently when the relative holonomies
`R_1^T R_i` have no common fixed vector. This supplies both an exact diagnostic
and a quantitative lower bound if B_pair can be controlled under the actual law.

Three cautions follow immediately:

1. For two paths in the SU(2) adjoint, `R_1^T R_2` is an SO(3) rotation and
   always has a fixed axis. Therefore `||(R_1+R_2)/2||_op=1` for every pair.
   Nontrivial two-path transport alone cannot contract all color directions.
2. With `R_1=I`, `R_2=diag(1,-1,-1)`, `R_3=diag(-1,1,-1)`, one gets
   `B_pair=8I`, `Abar=diag(1/3,1/3,-1/3)` and norm exactly 1/3.
3. Replacing any fundamental path holonomy g_i by -g_i leaves its adjoint
   transport unchanged. The diagnostic is blind to center signs. It cannot
   alone pay all Z2 center-sector or noncontractible fundamental-holonomy costs.

## What is still needed to use these lemmas

The anchor/dephasing matrices and graph constants are computable directly
from the original configuration. A useful next estimate would control their
small eigenvalues, jointly with Wilson/source weights, at fixed physical
block size. One then needs an actual physical slab comparison, including
center information and the source's norm. Neither merely averaging these
matrices nor measuring their means establishes that comparison.
