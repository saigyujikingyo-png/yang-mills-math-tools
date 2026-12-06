# Independent directed review of SLAB-FRAME-ETD04

2026-12-06. Reviewed the complete SLAB-FRAME-ETD04.md draft at the supplied
checkpoint a6ec423b41fb4b1f3dc5b55894e440a82087dfbe. Scope: SF1, SF2,
SF2a/b, SF3 and SF4, with the resulting common-law interface and comparison
to the preceding CE path theorem. This review is analytic: no random
tests were rerun and no existing repository file was changed.

## Verdict

**The principal finite statements pass. No invalid algebraic identity or
missing factor was found in the full-slab reduction, Jensen comparison,
two-sided factorization, polar rounding, or stated rank/winding bounds.**

One sentence in SF2b needs a precise reading or wording repair: merely
commuting remaining holonomies do not suffice for a one-sided frame.
Their common sign-eigenvector condition must be stated. The actual-law
probability/rank budget remains conditional as already acknowledged.

| Part | Status | Specific qualification |
|---|---|---|
| SF1 original Wilson slab | Pass | Use the explicit magnetic representative on the direction-2 cut and direction-3 wrap; preserve period-two parallel cells. |
| SF2 symmetric Jensen | Pass | Every chosen map must preserve any external fields and depend only on the frozen complement. |
| SF2a left quaternion phase | Pass | On the physical slab there are no fields; nontrivial left multiplications would not generally fix arbitrary nonzero added fields. |
| SF2b two-sided factorization and example | Pass | Four maps mean two independent global phase signs, not independent signs at every vertex. |
| SF2b one-sided generalization sentence | Conditional / wording repair | Replace vague commuting compatibility by the actual simultaneous holonomy eigensign condition. |
| SF3 polar lemma and rank margin | Pass | Invertibility or a positive certified rank margin is essential; small connection energy alone is insufficient. |
| SF4 trace and winding bounds | Pass | These are exchange-defect lower bounds, not partition-ratio lower bounds. |
| SF5 actual-law acceptance | Pass as an implication | The useful distribution of its cost C(X) is not supplied by any isolated zero-cost example. |

## 1. SF1: the whole twist is genuinely represented

Let the private direction-2 links start at x2=N2-1. A face involving
direction 2 has its two direction-2 links at the same x2 coordinate,
with bases differing only in a transverse direction. Thus it either
contains two private links or none. With transverse periods at least
two the two positive links are distinct, including the period-two case.
There are exactly 3 N0 N1 N3 affected faces and no one-, three-, or
four-private-link action terms.

For j<2 the plaquette product is

    B_e u_y A_e^(-1) u_x^(-1),

whose real part is `u_x dot (B_e u_y A_e^(-1))`. For j=3 the standard
orientation gives

    u_x A_e u_y^(-1) B_e^(-1).

Taking the inverse and cycling the real trace gives the same bilinear
form. The temporal sign eta_e is central. Hence

    R_e(v)=eta_e B_e v A_e^(-1)

is exactly the affected Wilson interaction. Left and right unit-quaternion
multiplications preserve orientation on R4; the central -I map in four
dimensions also has determinant +1. Thus R_e is indeed in SO(4).

The chosen 23 magnetic cocycle is the complete stack at x2=N2-1,
x3=N3-1. All and only its sign-changing faces are inside this private
slab. The direction-3 wrap sign tau therefore represents the actual
magnetic sector, not the local two-face proxy from CE. Unaffected action
terms and action constants are common between m=0 and m=1. Summing
the original temporal bits afterwards gives exactly the common exterior
weight times Z0(X)+Z1(X); no independent-background substitution occurs.

This is the decisive valid connection to the earlier path result: the
private set has been enlarged so that the whole magnetic twist is
represented while the original action remains exactly pair-only.

## 2. SF2: both directions of Jensen use the correct laws

For fixed X let P_m be the normalized private-spin law with partition
Z_m. For either Haar map Q or Q^T, Z1/Z0 is the P0 expectation of the
exponential of the transformed sector-1 action minus the sector-0 action.
Jensen gives a lower bound on its logarithm. Averaging the two bounds
produces the actual matrix average

    M_e=(Q_x^T R_e Q_y+Q_x R_e Q_y^T)/2.

The lower bound is bounded below by
`-sum J_e ||tau_e M_e-R_e||`. Applying the same argument to Z0/Z1
under P1 gives the other side, because

    ||tau_e M_e-R_e||=||M_e-tau_e R_e||.

There is no use of P0=P1, independence of spins, or an involution. If an
external field is present, Q_x h_x=h_x also implies Q_x^T h_x=h_x, so
both changes preserve it. A general finite family of field-preserving
Haar changes works by averaging the Jensen lower bounds before taking
the operator norm. The claimed cancellation does not require separately
normalizing different sectors or changing the reference law midway.

## 3. SF2a/b: quaternion order and cooperative holonomies

For left phases l_x=c_x+s_x n_x, direct multiplication gives

    (bar(l_x) B_e l_y B_e^(-1)
      +l_x B_e bar(l_y) B_e^(-1))/2
      =c_x c_y-s_x s_y n_x Ad_(B_e)(n_y).

Thus SF2a's C_e and its norm identity are correct. If
Ad_(B_e)(n_y)=eta'_e n_x, then C_e is the real number
`cos(eta'_e theta_y-theta_x)`. For a target sign tau,
`|cos(phi)-tau|=1-tau cos(phi)`. Replacing exact sign parallelism by
a defect d_e costs at most |s_x s_y|d_e. The displayed inequality
therefore has the correct sign and constant.

For the two-sided map Q_x(u)=l_x u r_x^(-1), its transformed transport is

    l_x^(-1) B_e l_y u r_y^(-1) A_e^(-1) r_x.

Factoring R_e on the right leaves the left factor
`l_x^(-1) B_e l_y B_e^(-1)` and the conjugate of
`r_x^(-1) A_e r_y A_e^(-1)` on the right. Consequently independent
GLOBAL reversals of the left and right phase fields factor their four-map
average exactly as written. The operation order and conjugation in SF2b
are correct. Since both averaged quaternion norms are at most one,

    ||L_(C_L) Right_(bar C_R)-tau_L tau_R I||
       <=|C_L-tau_L|+|C_R-tau_R|

follows from adding and subtracting tau_L Right_(bar C_R). The product
of the two target sign fields must remain exactly tau; the draft pays it.

In the explicit example, conjugation by i sigma3 flips n=i sigma1.
The B boundary has signs (-,+) in directions (1,3); A has (-,-).
Their products are (+,-), exactly the prescribed pure-3 twist.
The constant map Q(u)=n u n^(-1) is an admissible involution of S3, and
all other bond signs are unchanged. Thus equality of the two conditional
partition functions at every beta is exact. The two individual-side
obstructions also follow by transporting around the two fundamental
loops; a variable frame does not evade them.

### Wording that must not hide a false implication

The phrase "P3 trace zero and other commuting-compatible directions"
cannot be replaced by "the other holonomies commute with P3". Consider

    P1=P3=i sigma3.

They commute. A one-sided frame for pure 3 sign would require the same
nonzero vector n to obey

    Ad_(P1)n=n,       Ad_(P3)n=-n,

which is impossible. The precise condition for a chosen one-sided sign
field s_e is the existence of a unit vector n_root such that, for EVERY
closed path gamma based at the root,

    Ad_(P_B(gamma)) n_root = (product_(e in gamma) s_e) n_root.   (REPAIR)

This is necessary and sufficient: propagate n from the root along a
spanning tree; the equation makes all alternative path choices agree.
Contractible loops must be included when the frozen connection is not
flat. In particular, for a flat boundary connection, a trace-zero P3
and central holonomies in all the other fundamental directions give a
sufficient example for pure 3 sign. If "compatible" was intended to
mean REPAIR, the claim is correct but should say so explicitly. The
draft's two-sided example itself illustrates why plain commutation is
too weak.

## 4. SF3: Sylvester identity, polar factors and rank price

For M=US, N=VT and Y=I-U^T V,

    U^T(M-N)=S-U^T V T,
    (M-N)^T V=S U^T V-T.

Subtracting gives exactly S Y+Y T. With the real Frobenius inner
product,

    <Y,SY+YT> >=(sigma_min M+sigma_min N)||Y||_F^2.

The right side of the Sylvester identity has norm at most 2||M-N||_F,
so the stated polar perturbation bound, including its factor two,
follows. No normality of M,N or symmetry of Y is needed.

The polars of X_x R_e and tau_e R_e X_y are Q_x R_e and
tau_e R_e Q_y. Multiplication by orthogonal matrices converts their
difference to the exchange defect with the same norm. The use of a
Frobenius upper bound for the operator norm is safe. The conditions
Xh=X^T h=h imply X^T X h=h and therefore polar(X)h=h.

Along each tree edge, the minimum singular values differ by no more
than the residual's operator norm, hence no more than its Frobenius
norm. Summing along at most h edges and applying Cauchy-Schwarz gives

    s_x >= s_root-sqrt(h E_tau).

If this is sigma>0, every denominator s_x+s_y is at least 2 sigma.
The final bound `sqrt(sum J_e^2) sqrt(E_tau)/sigma` follows. The full
matrix rank requirement is not lost in this reduction.

## 5. SF4: winding lower bounds and rank-two regression

Products of the edgewise transformed matrices telescope to
Q_root^T H_gamma Q_root. Replacing each factor by its signed target
costs at most the sum of operator-norm edge defects. Trace invariance
and |tr D|<=4||D|| give on an odd-sign cycle

    sum delta_e >=|tr H_gamma|/2.

For the actual left-right quaternion representation,
`tr H_gamma=+/-4 Re(P_B) Re(P_A)`. Cauchy-Schwarz on each disjoint
length-N3 cycle consequently gives precisely

    sum_e delta_e^2 >=(4/N3) sum_(x0,x1)(Re(P_B)Re(P_A))^2.

The factor four is correct. The signs from frozen temporal twists do
not affect its square.

For H=diag(I2,R(pi/2)) and X=diag(0,0,1,-1), direct block multiplication
gives XH=-HX. The constant field has zero energy on the specified odd
cycle while its rank is two. An invertible anticommuting X would imply
similarity of H and -H, contradicted by trace 2 versus -2. Equal
left/right SU(2) angles pi/4 realize this SO(4) holonomy as conjugation,
fixing a two-plane and rotating the complementary plane by pi/2.

For central flat transports, each column of Q obeys the antiperiodic
vector Laplacian lower bound 4 sin^2(pi/(2N3)) on each winding cycle.
Summing four columns and using ||D||_op^2>=||D||_F^2/4 gives the stated
lower bound 4 V_s sin^2(pi/(2N3)). The isoclinic left-quaternion phases
attain it, so the minimum is exact, including period N3=2 with its two
distinct positive bonds. Their symmetric average is tau_e cos(pi/N3)
on the winding bonds, yielding the stated Jensen upper cost
beta V_s[1-cos(pi/N3)]. The refinement scaling is also correct.

None of these lower bounds on a particular exchange defect is a lower
bound on the actual free energy or a mass. The draft maintains that
distinction, which is essential.

## 6. Connection to CE and the remaining hypothesis

The earlier CE path construction established a collective Haar map that
canceled strong local fields but flipped only a local two-face pattern.
It explicitly did not identify that pattern with a magnetic tube twist.
SF1 now resolves that representational obstacle by eliminating the
entire cut layer: there are no external fields on private variables,
the full original affected action is pair-only, and the target sign
pattern is the complete magnetic stack. SF2 supplies a new quadratic
phase cost by averaging inverse maps before absolute bounds; SF2b uses
both actual boundary connections instead of suppressing one of them.

This is a substantive, valid extension of CE. Its remaining gap is
probabilistic and scale-dependent: an actual common-law distribution of
C(X), full-rank margins and compatible phase/frame defects at a fixed
physical scale. The exact cooperative background proves possibility,
not typicality. SF3's rank-two example and SF4's central-background
bound honestly block two shortcuts to claiming that distribution.

Finally, SF5 follows pointwise from |b_X|=tanh(|log(Z1/Z0)|/2), then
averaging under the exact exterior law proportional to Z0+Z1. The
tail-cost bound requires no independence. It remains an implication
until the required actual-law cost probabilities are established.

### Three-sentence next-input statement

Construct measurable two-sided phase/axis fields on the actual coarse
slab common law and prove joint source-weighted bounds for their phase
increment and covariant axis-defect costs, retaining the Z0+Z1 weights.
If using the polar branch, pay a joint noncollapse probability for its
singular-value margin alongside the connection-energy bound, rather
than substituting a small relaxation eigenvalue for rank control.
Those estimates can enter SF5 or a correctly conditioned CB1 separator
directly: SF1 has already supplied the full magnetic-sector comparison,
so no additional local-to-magnetic identification should be claimed as
missing here.
