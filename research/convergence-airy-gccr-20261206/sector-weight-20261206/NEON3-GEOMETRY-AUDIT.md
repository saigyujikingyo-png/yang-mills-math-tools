# Third Neon reply: single twist, quotient nodes, and the corrected P1 target

2026-12-06. This note audits the newly supplied third-round text while
preserving the current goal: actual full physical-source contraction.
Exact finite statements, free diagnostics and conjectures are distinguished.

## 1. Single spatial twist is a useful simplification

The previously proved coordinate-even comparison includes m23=1 with
other spatial twists zero. It requires only one change of spatial transfer
direction. In the original temporal quantization, the flat projective
holonomies P2=i sigma2, P3=i sigma3 force P1=+/-I. The common centralizer
has zero Lie algebra, so continuous adjoint constant modes are removed;
two discrete classical orbits remain. The full neutral projection selects
the even vacuum combination in the decoupled two-well perturbative model.

It does not eliminate the cost of restoring the full electric Hilbert
space. A local-vacuum/neutral reconstruction is a distinct target and needs
its field/phase matching; it cannot silently replace the all-sector H0
target in this project.

### Transfer positivity is stronger than Hermiticity

For the ordinary Wilson transfer used here, A=M K M>=0 with K>=0 and
positive magnetic M, including static signed plaquettes. Negative entries
in a spin-network basis do not negate operator positivity. Even periods
can be retained to match the previous geometry, but they are not needed
to rescue positivity from a merely Hermitian A in this construction.
For an arbitrary Hermitian surrogate, an even power would indeed be
necessary; that is not the actual Wilson factorization.

### Full free neutral oscillator sum

For single m23 twist, the three colors have spatial half-shift patterns
(0,1/2,1/2), (0,0,1/2), (0,1/2,0). The two remaining center characters
are respectively (1,1), (1,0), (0,1). Averaging the four Fock characters
projects to the neutral oscillator trace. It removes single oscillators;
the lowest neutral energy is 2pi/L, with 20 two-boson states at that energy.

The leading purity term is 40 exp(-2pi rho). Independent sums give:

| rho | leading lowest-level term | full projected free-mode diagnostic |
|---:|---:|---:|
| 2 | 1.39493694248e-4 | 1.41385055122e-4 |
| 2.5 | 6.02806910156e-6 | 6.04722492583e-6 |

Thus the incoming 1.39e-4 and 6.03e-6 are accurate leading-level estimates,
not the complete free sums. Both complete diagnostics still lie below
1/4097. The code compares symmetric mode cutoffs 3 and 4 using 45-digit
arithmetic. This is not an interval tail certificate or an interacting
Wilson bound, and no epsilon_n(rho=2) spatial-ascent theorem is supplied.

## 2. A zero-action center-fixed SU(2) configuration does exist

Let a=exp[i pi sigma3/(2L3)], U3(x)=a, and U1,U0 be central constants.
Put w=i sigma1 and define a periodic vertex assignment, for 0<=l<L3,

    g_l=a^(-l) w a^l.

Then g_l a g_(l+1)^(-1)=a on nonseam links and equals -a on the closing
link, while all transverse central links are unchanged. This explicitly
implements the center cut as a gauge transformation at that configuration.
Symbolic checks at L3=2,3,4 validate the finite-lattice identity.

A constant conjugation w only sends a to a^(-1), not to the configuration
with one flipped cut link when L3>1. Holonomy conjugacy proves the quotient
statement; the position-dependent g_l is its link-level realization.

There is a second quotient correction. Varying the axis n in
P3=i n.sigma gives a single conjugacy class, not an S2 of distinct points
in Q. On the untwisted flat toron space (T^3)/Weyl, the C3 fixed locus
has four points: P1,P0 independently +/-I and Tr P3=0. This does not
classify the entire nonflat fixed locus, which may have additional strata.

## 3. The proposed U(1) magnetic barrier is absent

In U(1), the center cut has no fixed gauge orbit, and its positive quotient
distance can be established from the noncontractible loop phase. However,
positive distance is not a magnetic action barrier. The explicit path

    U3(x;s)=exp(i pi s/L3), U1=U0=1, 0<=s<=1,

has every plaquette equal to 1 and magnetic action zero. Its endpoint is
gauge equivalent to the center flip of its start. This works in the same
untwisted periodic slice as the incoming (k1,k3)=(0,0) discussion.

Therefore the statement that only SU(2) admits a low-magnetic-barrier
path between a configuration and its center flip is false. The spectral
question concerns the actual Doob transition conductance, including its
Perron weight, transverse fluctuation entropy and physical time scale.

Even the presence of fixed nodes is insufficient by itself. The isolated
SU(2) class rotor has zero magnetic action, center-fixed trace-zero
holonomies, and a center-odd character eigenvalue I2(beta)/I1(beta) tending
to 1. Its defect is asymptotically 3/(2 beta). The numeric control records
this eigenvalue; it is not a claim about the interacting three-loop model.

For continuous odd gauge-invariant functions, the fixed-locus nodal
condition is pointwise meaningful. General L2 sources have no prescribed
value on a measure-zero set; an argument using such values requires a
regularity/trace or capacity statement. No lower bound on transition
conductance follows from nonempty fixed locus alone.

## 4. Four-background topology and weights

FOUR-BACKGROUND-TOPOLOGY-REPAIR.md gives the precise correction. The
positive odd-projector trace is a DIFFERENCE of integer- and half-integer
twist partition functions for k1=1, not a positive integral confined to
half-integer Q. Small weighted average also does not require each
conditional background value small unless its weight has a lower bound.

The continuum bundle relation Q=-k.m/2 mod1 is a statement about each
specified twist bundle. Applying a geometric lattice charge requires its
interpolation/regularity conditions. No restriction to admissible small
plaquettes is inserted into the ordinary Wilson measure here.

## 5. Three-loop specification is usable, with an explicit validity gate

The independent 6j/9j implementation and Haar test are in
SPARSE-AND-THREE-LOOP-REPORT.md. The three reduced calibrations and the
1/4,1/3 vacuum moments pass; all 99-by-99 magnetic entries at jmax=1 agree
with independent quaternion-polynomial Haar integration to about 2e-15.
The cubature degree-8 moment identities themselves use exact Q(sqrt5).

The fixed-center/inversion blocks and diagonal-preserving Metzler shadow
are appropriate definitions for this reduced model. A scalar W shift
preserves each relative spectrum for both true and Metzler matrices. The
selection rules need not imply nonzero matrix entries; additional 6j/9j
zeros are respected by the implementation.

Actual dimensions are 280,735 at jmax=6 and 1,325,745 at jmax=8; the
largest individual 64-symmetry block has 8,470 and 34,497 states. This is
not a reason to abandon it, but a dense whole-matrix implementation would
be inappropriate. The audited prototype computes jmax=1,1.5 only.

At the latter cutoff, beta=4 gives a weighted odd probability greater
than 1/2 and an odd top eigenvalue greater than the even top eigenvalue.
Those violate positive-seam/Perron consequences of the full model. They
are truncation diagnostics, not physical probabilities or a physical
asymptotic. The true magnetic collar and positive electric tail are now
required before any such number is used in the H3 logarithmic formulas.

Finally the alternatives 1-c/beta versus 1-c/beta^(1/3) do not exhaust
the possible center-odd asymptotics. Local neutral excitations and
center-sector tunnelling can have different scales. The concurrent
upstream NEON-III-CENTER-BALANCE.md goes further: for the actual
untruncated untwisted one-vertex model it proves an odd-gap upper bound
C exp(-c sqrt(beta)) for sufficiently large beta. Its independent review
is in UPSTREAM-ODD-LOCALIZATION-REVIEW.md. This rules out either proposed
polynomial lower bound in that reduced model, without determining its
exact tunnelling asymptotic or the growing-lattice physical gap.
