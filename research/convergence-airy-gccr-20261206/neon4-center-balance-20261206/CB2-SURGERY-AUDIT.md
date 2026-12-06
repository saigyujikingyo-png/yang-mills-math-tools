# CB-2 audit: Haar preservation survives; independent director signs do not flip the twist

2026-12-06. Independent exact algebraic audit of Neon's fourth-round
RP2 frame surgery. The counterexample below is on the original finite
lattice, with no representation cutoff or Monte Carlo approximation.
The concurrent PAIRED-WEYL-SEAMS.md repairs the principal sign defect
by retaining a common sign choice at a crossing.

## 1. Statements to retain and statements to replace

| Incoming statement | Audit |
|---|---|
| Left multipliers depending only on untouched links preserve product Haar | Correct, by conditional Haar invariance; no smooth Jacobian is needed |
| The raw SU(2) map is an involution | False: its square is the two full center-cut flips; its fourth power is identity |
| The map descends to an SO(3) involution | Correct if the rotation axes as unoriented lines depend only on the untouched SO(3) data |
| Separate RP2 parallel-transport signs suffice for the crossing trace to flip | False: their product must be +1 |
| Consequently the forced active-set label always flips | False; a flat full-lattice counterexample keeps chi=+1 |
| Pure director Dirichlet energy is the complete small-cost budget | False without an additional coherent center-sign budget |
| Jensen gives a free-energy upper bound for every Haar-preserving map | Correct, but the actual action difference must be retained |

The failure is a discrete sign/topology issue. It does not invalidate
the useful Haar-preserving change of variables or the corrected
paired-sign exchange developed concurrently.

## 2. Conditional Haar preservation and the precise order of the map

Write the link variables as (Y,Z), where Y denotes every untouched link,
and Z denotes the direction-2 and direction-3 cut links. Let

    Psi(Y,Z)=(Y,{R_e(Y) Z_e}_{e in the cuts}),
    R_e(Y)=i n_e(Y).sigma,  R_e(Y)^2=-I.

For fixed Y this is a product of left translations. Fubini and left Haar
invariance show that Psi preserves the complete product Haar measure.
The inverse uses R_e(Y)^(-1). Measurable dependence on Y suffices.
If the axes are chosen using modified Z variables, this proof no longer
applies and a separate measure-preservation argument is required.

Because Y is unchanged,

    Psi^2(U)_e=-U_e on both cut sets, unchanged elsewhere,
    Psi^4=id.

Thus Psi is not an involution on raw SU(2)^E. Both squared cut flips
are physical center symmetries and leave every plaquette unchanged.
If Ad R_e depends only on the untouched SO(3) variables, the map is
well-defined on SO(3)^E and its square is identity there. Dependence on
SU(2) lift signs needs to be checked before asserting descent.

Gauge equivariance is a further property, not a consequence of conditional
Haar preservation. In particular there is no deterministic covariant
nonzero axis at an untouched configuration fixed by every global
conjugation. Gauge fixing or an auxiliary frame with its transformation
law can handle that issue; it cannot remove the crossing sign below.

## 3. General crossing algebra and the missing paired sign

At a direction-(2,3) crossing plaquette write

    a=U2(x), b=U3(x+2), c=U2(x+3), d=U3(x),
    P=a b c^(-1) d^(-1).

Let the four cut multipliers be

    R=R2(x), S=R2(x+3), T=R3(x), H=R3(x+2),
    R T=-T R.

The exact transformed plaquette is

    P'=(R a)(H b)(S c)^(-1)(T d)^(-1).

Assume precisely the incoming director parallelism:

    d S d^(-1)=epsilon2 R,
    a H a^(-1)=epsilon3 T,       epsilon2,epsilon3 in {+1,-1}.

Moving these factors through the plaquette gives

    P'=epsilon2 epsilon3 R T P R^(-1) T^(-1)
      =-epsilon2 epsilon3 (R T) P (R T)^(-1).          (S.1)

Therefore

    Tr P'=-epsilon2 epsilon3 Tr P.                    (S.2)

The desired crossing trace flip requires epsilon2 epsilon3=+1.
Both (+,+) and (-,-) work. The independent RP2 signs allowed in CB-2
also include (+,-) and (-,+), for which the trace is unchanged.

For a face intersecting only one cut the corresponding exact formula
is P'=epsilon R P R^(-1). Hence absolute traces are preserved under
director parallelism, but extra signed plaquette flips remain. Their
global cohomology is not fixed by the local absolute-trace statement.

## 4. A flat full-lattice counterexample at even sizes 2 and 4

Choose constant auxiliary axes

    R=i sigma1, T=i sigma2, R T=-T R.

On any periodic four-torus with periods at least two, put U2=R on the
single complete cut H2 and set every other link to I. This is flat:
every original SU(2) plaquette is I. The constant director R on H2
is parallel on all tangent edges. The constant director T on H3 is
parallel up to sign on all tangent edges: transport through U2=R
gives -T, which is explicitly allowed by Neon's RP2 hypothesis.

The proposed surgery gives

    U2'=-I on H2,  U3'=T on H3,  all other links I.

Again every plaquette is I, because -I commutes with T. In particular
at each crossing

    P=R I R^(-1) I=I,
    P'=(-I) T (-I)^(-1) T^(-1)=I,

instead of P'=-I. The two holonomies change from (P2,P3)=(R,I) to
(-I,T); their commutator is I both before and after.

At the full active set, z=0 and the spatial twist cocycle is nontrivial
modulo edge and temporal coboundaries. The compatible forced label is
m=0 and chi=+1 for both configurations. Thus the map fails to flip the
actual forced label, not just a chosen representative of the twist sheet.

The frame fields are constant functions of the untouched data (or a fixed
auxiliary frame), so they satisfy the stated triangular dependence.
The algebraic counterexample is independent of how one later imposes
gauge covariance on the selection rule. Its director sign mismatch
is gauge invariant. The flat connection can also be gauge-transformed
to distribute its noncentral holonomy smoothly along direction 2;
the RP2 director then has nontrivial sign holonomy. This is not a
large-plaquette or numerical-cutoff artifact.

Using normalized Wilson action S_m=beta sum_p(1-(-1)^(m t_p) w_p),
the proposed map incurs

    S_1(Psi U)-S_0(U)=2 beta N0 N1,                   (S.3)

whereas every adjoint director parallelism defect is zero. Thus a
Dirichlet energy that identifies n with -n cannot by itself control
the twisted Wilson action difference. The missing center-sign term
persists in a neighborhood of this flat configuration.

Exact checks:

| Periods | Links | Plaquettes per configuration | Negative allowed director transports | Crossing faces not flipped | Delta S / beta |
|---|---:|---:|---:|---:|---:|
| (2,2,2,2) | 64 | 96 | 4 | 4 | 8 |
| (4,4,4,4) | 1024 | 1536 | 16 | 16 | 32 |

All original, once-transformed and twice-transformed plaquettes were
checked to be exactly I. Psi^2 is nontrivial in SU(2), trivial in SO(3),
and Psi^4 is exactly identity. A separate Pauli-matrix calculation
checks (S.1) in all 4,096 Q8 edge quadruples, 1,024 for each sign pair.
See cb2_surgery_checks.py and CB2-SURGERY-CHECKS.json.

## 5. The corrected paired-sign construction is consistent

The concurrent PAIRED-WEYL-SEAMS.md uses a fixed orthogonal pair A,B
in tree-gauge coordinates and explicitly toggles the joint magnetic bit:

    J(U,k,m)=(Psi U,k,m+1).

It asserts Haar preservation, J^4=id, and J^2 equal to physical center
cuts, rather than a raw SU(2) involution. At a crossing its defect is

    delta_p=min_(epsilon=+/-1) [
      ||B^(-1) a B-epsilon a||+
      ||A^(-1) d A-epsilon d|| ].

The SAME epsilon is essential. The triangle inequality applied to the
two factor moves in (S.1) proves

    ||P'+(AB)P(AB)^(-1)||<=delta_p.

This cancels the explicit toggle in the corrected Wilson plaquette.
In the counterexample above, one commutation sign is negative and the
other positive, so delta_p=2; its cost is not falsely declared zero.
After J, both signs reverse, and minimization over a common epsilon
makes delta_p invariant under J. This confirms the local sign repair
in PW1--PW2. It is not a contradiction with the counterexample.

Global two-axis choices and site-dependent covariant fields are different
constructions. For site-dependent fields the analogous defect must
include their actual parallel transports and the same paired-sign rule.
Director mismatch alone is insufficient.

## 6. Exact covariance is an additional, highly restrictive hypothesis

A parallel RP2 director on a surface exists only when the surface
holonomies preserve one common unoriented line. Their holonomy group
must lie in the line stabilizer, an O(2)-type subgroup of SO(3).
Two separately labelled orthogonal parallel lines restrict the common
holonomies further. Generic noncommuting holonomies need not preserve
any such line.

Transporting a chosen axis along a spanning tree is always possible;
non-tree cycles impose the additional consistency conditions. They
must be estimated, not discarded.

There is also a direct tension with triangular selection. Conditional
on untouched links, the cut variables still have an absolutely
continuous positive Wilson density relative to product Haar. Fixed
axes satisfying Ad_a v=+/-w constrain a cut link a to two one-dimensional
cosets in the three-dimensional group. Such exact transport conditions
have Haar measure zero. A triangular map therefore cannot impose them
on arbitrary fluctuating cut links merely by selecting its axes from
the untouched complement. Approximate transport with a paid defect
is the appropriate quantitative object.

## 7. Jensen is valid, but uses the full action cost

Let Z_(n,m)=2^(-3) sum_k integral exp[-S_(k,m)(U)] dU.
For each k and each auxiliary choice omega, suppose Psi_(k,omega)
preserves Haar. Let mu_0 be the actual normalized positive joint law
of (U,k) with m=0. For an auxiliary distribution independent of (U,k),

    Z_(n,1)/Z_(n,0)
      =E_(mu0,omega) exp[-Delta S_(k,omega)(U)],
    Delta S_(k,omega)=S_(k,1)(Psi_(k,omega)U)-S_(k,0)(U).

Consequently

    F_(n,1)<=E_(mu0,omega) Delta S_(k,omega).           (S.4)

This exact change-of-variables/Jensen bound does not require a
pointwise forced-label flip. It remains true for the counterexample,
where the full action cost is positive. One cannot replace Delta S
by its adjoint director energy unless all missing center signs and
all other plaquette errors have also been controlled.

Averaging over K choices of seam location is a normalized average;
it does not automatically produce a negative log K entropy benefit.
Choosing an optimizing map from modified link variables can likewise
destroy triangular Haar preservation. Either improvement needs its
own explicit change-of-measure or multiplicity argument.

The valid next target is the actual relative-action/overlap budget of
the paired map, including its center-sign defects and Perron or
thermal weights. No weak-coupling or physical-scale small-cost
estimate follows from Haar preservation alone.
