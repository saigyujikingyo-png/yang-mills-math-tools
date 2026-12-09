# Concurrent ETD34 intake: signed powers, source completion, physical admission

2026-12-08. Incoming preserved head:
`0e055af47500989c9c458104e9e36a9af8d6407e`.
This is a **zero-count scoped intake**, not a new ETD return. No incoming
checker was rerun. No independent-model, formal-proof, interval, or new
physical-spectrum validation is claimed.

## Read scope

Read the complete incoming files:

* `../../etd34-physical-signed-20261208/cycle_physics/CP1-SIGNED-POWER.md`;
* `../../etd34-physical-signed-20261208/cycle_physics/CP2-CUTOFF-DEPTH.md`;
* `../../etd34-physical-signed-20261208/root/R1-SINGLE-CUT-PHYSICAL-SPECTRUM.md`;
* `../../ETD34-PHYSICAL-SIGNED20.md`.

Also read the complete
`../../etd34-physical-signed-20261208/root/R2-PHYSICAL-CENTER-QUOTIENT.md`
solely to resolve CP1's reference to physical-center admission. The summary
file alone does not specify that law. This intake checks the overlap and
normalization/scope interfaces; it is not a cold audit of every result in
the concurrent twenty-return packet or of CP2's likelihood-limit proof.

## 1. Substantial overlap: CP1–CP2 and PM1

Both streams start from the same actual operator pair
`B=T*T`, `D=Q*Q`, on the original input marginal pi. Both preserve signed
path integration before any absolute value, use the positive spectral
measure of B, and retain the root of a power estimate. Both consequently
repair the vanishing long-cycle telescoping certificate in the inherited
APO20 fully specified conditional rotor. They do not discover a new exact
rotor spectral gap, and neither proves that its engineered exterior is
typical under the full Wilson law.

The precise interfaces differ:

| Interface | Incoming CP1–CP2 | Present PM1–PM2 |
|---|---|---|
| Retained actual row quantity | `u_k=|B^k|1`, with signed composition before modulus | `J_k=int (B^k)^2/D^k` |
| Pointwise/source form | `<f,Bf> <= ||f||^(2-2/k) (int u_k |f|^2)^(1/k)` | `B^(2k) <= M_(D^k J_k)` |
| Relation of row quantities | `u_k<=sqrt(J_k)` | Uses the actual transported weight `D^kJ_k` |
| Conditional rotor bound | Product total variation, all-spin bound `a_n<=a_2^(n-1)` | Uniform full-character tail using `a_n<=q^(n-1)`, `q=beta/(beta+3/2)` |
| Fixed conditional reserve | `||T||^2<=a_2^w` at logarithmic k | `||T||^2<=q^w` at logarithmic k |
| Source completion | Actual source tails/Gram completion are required | Explicit transported Gram and paid one-sided adjoint-range completion |

Thus CP2 provides a sharper conditional estimate and a separate detailed
likelihood-cutoff analysis. PM1's multiplication-operator majorant and
PM2's source/completion budget are useful formulations, but the shared
headline claim—recovering a dimension-uniform conditional certificate from
growing signed powers—must not be described as exclusive to PM1.
`D^kJ_k` and `u_k` are different actual source weights; this intake asserts
no general pointwise ordering between them beyond the displayed incoming
`u_k<=sqrt(J_k)`.

**Deduplication consequence:** a combined novelty ledger should merge or
cross-reference this shared mechanism rather than award two independent
discoveries of the same fixed conditional reserve. The present intake
adds zero events. The existing PM event log records work performed at the
original baseline; it is not a claim of exclusive discovery against these
preserved concurrent commits.

## 2. PM2 and R1 are complementary, with different objects to pay

PM2 is a general same-law signed-operator acceptance criterion. For a
finite source frame F, its actual weighted Gram gives

    ||T P_F||^2 <= theta_F^(1/(2k)).

A separately paid approximation `||T-T0||<=epsilon`, with
`F` containing `range(T0*)`, gives

    ||T||^2 <= theta_F^(1/(2k)) + epsilon^2.

This is an orthogonal-domain completion. It does not identify a generic
message T with the physical transfer, compute theta_F, or make the exact
nonlinear half-block messages into bounded-degree polynomials.

Incoming R1 instead constructs a specific physical object. At fixed static
magnetic background it retains the Gauss-projected Wilson transfer A, its
actual magnetic multiplier, and two complete interacting half-blocks. One
ordinary kinetic crossing is replaced by the inherited positive polynomial:

    F_(N,J) = A^q A_J A^q,  N=2q+1.

Its omitted character sum supplies quadratic-form positivity in addition
to the separate pointwise comparison. This distinction is essential:
pointwise kernel order alone would not justify its one-sided min–max bound.
The result is

    ||A^N-F_(N,J)|| <= epsilon lambda_0^N,
    kappa (a_j/a_0) <= (lambda_j/lambda_0)^N
                       <= min(1, a_j/a_0+epsilon).

The complete finite matrix is the Gram of the propagated messages
`sqrt(k_alpha) A^q M phi_alpha`. It is not a bare initial-source Gram or
the independent rotor matrix. All modes beyond its rank have their paid
normalized error bound. Orthogonality remains to the original vacuum;
R1 does not equate the two Perron vectors.

There is no algebraic conflict with PM2's epsilon-squared term. R1 bounds
the eigenvalues of a specific physical block by a one-cut form comparison;
PM2 bounds a squared signed norm by an orthogonal split of its input
domain. Neither estimate may replace the other's hypotheses or residual
matrix. Both reuse the older positive separator machinery; that inherited
machinery is not additional novelty in this intake.

## 3. The physical center law is actual, but is not the periodic class law

Incoming R2 fills an important admission interface with an explicitly
different probability law. At one fixed magnetic background it sets

    pi(dU)=Omega(U)^2 dU,
    p_N(U,V)=A^N(U,V)/(lambda_0^N Omega(U) Omega(V)),

then quotients the raw spatial configuration space by the finite global
center group H. The operator itself already contains the local Gauss
projections. Its actual lifted pair law has a relative endpoint gluing h
and character channels S_chi,N; their marginals are the true quotient of
pi. The center action is used on raw configurations, where it is free,
not incorrectly assumed free on gauge-orbit space.

The displayed sector unitary matches S_chi,N with the original physical
electric sector of `(A/lambda_0)^N`. Hence PM1 or CP1 can be applied to this
admitted law with these actual marginals, after using the same specified
operator and character. A bound proved for the frozen APO20 rotor cannot
be transported into it merely because the formulas have similar notation.
The quantitative posterior/source budget is still required.

The relation to the original periodic twisted partition functions is

    Tr S_chi,N
      = (1/(|H| lambda_0^N)) sum_h chi(h) Tr(C_h A^N).

It is a Fourier **trace identity**, not an equality between the periodic
class measure and the vacuum-capped open-block law, and not an equality
`b_iso = E_nu chi`. R2 expressly denies that substitution. Its unpaired
constant section test can change when the measurable section changes;
the coordinates of a fixed physical source must change with the section.
The signed operator norm and closed-cycle quantities are invariant under
the corresponding conjugation.

For the original target `m=t23`, the physical-time choice remains part of
the contract: time 2 makes the target a temporal center insertion, whereas
time 0 treats it as a static magnetic background. R1 and R2 keep a fixed
static magnetic background while resolving temporal electric sectors.
One must not pool backgrounds with different vacuum normalizations, nor
replace the original m by the rotor endpoint sign or the newly constructed
open-block h without the displayed matching and trace operation.

Finally, all seven nontrivial center characters and the neutral centered
block `Q_N-Pi_1` are needed for the complete physical centered space. A
single binary signed channel does not cover the remaining electric sectors
or neutral excitations. The neutral centering is a separate input; this
intake does not automatically identify it with a bounded-marker channel.

## 4. Accepted status and remaining gate

The incoming files are compatible with the displayed PM scopes and supply
substantive overlapping and complementary mechanisms. Their main claims
have been read and reconciled, not independently re-proved or replayed.
They must remain preserved and credited. No exclusive discovery is claimed.

The common unresolved requirement is an actual, cutoff-uniform
physical-time source/operator estimate in the admitted channel, together
with the remaining neutral/electric coverage, source and field matching,
spatial extension, and continuum construction. The preserved concurrent
packet's `P1-PHYSICAL-SIGNED-POWER-SOURCE-NORM` gate remains OPEN, consistently
with the present packet's actual signed-cycle/source admission gate.
