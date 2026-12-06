# MF — a sharp limit for convex mixtures of slab frame maps

2026-12-06. Base: `52a56fa0f82c8cab32da432da231fa4862b282c2` of
`saigyujikingyo-png/yang-mills-math-tools`. This is cycle 1 of the requested
five-cycle round: construct a possible improvement, attack it, and retain
the repaired theorem and the resulting next input. Status on submission:
**PROVED-DRAFT**, subsequently **REVIEWED** by `five_cycle_rank` in
`MIXED-FRAME-REVIEW.md`, with exact finite controls and separately labelled
floating diagnostics. No physical-measure or mass-gap claim.

Dependency: [SLAB-FRAME-ETD04.md, SF1–SF4](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/52a56fa0f82c8cab32da432da231fa4862b282c2/research/convergence-airy-gccr-20261206/SLAB-FRAME-ETD04.md).
The proofs below use finite orthogonal-matrix algebra and the explicitly
diagonalized antiperiodic cycle Laplacian; no external theorem about Wilson
typicality is imported.

## Cycle record

**Construct.** SF2 improves an absolute exchange cost by averaging two
inverse frame maps before taking the norm. A natural next attempt is to
average many cooperative maps and hope that their defects cancel down to a
smaller, possibly refinement-uniform cost even on central backgrounds.

**Adversarial check.** The target on each edge is itself an orthogonal
matrix, an exposed extreme point of the operator-norm ball. The scalar
trace deficit of a convex average is exactly one half the average squared
Frobenius defect. Defects therefore cannot cancel in that scalar direction.
On an odd periodic winding cycle, the remaining squared cost has an exact
antiperiodic lower bound. An attempted edge-by-edge cancellation that
chooses inconsistent endpoint frames is not a mixture of admissible maps.

**Repair and return.** Retain arbitrary mixtures as valid comparisons,
but attach their sharp central-background floor, a general holonomy floor,
and a perturbation bound. The actual physical problem must pay the common
law of such backgrounds, use signed cancellations beyond the absolute
conditional estimate, or use a different class of transformations. Merely
adding more vertexwise linear frame maps cannot remove this obstruction.

## 1. Exact definition and valid Jensen comparison

Let a finite oriented graph have distinct directed cells, real orthogonal
transports `R_e∈O(d)`, prescribed signs `tau_e∈{−1,+1}`, and strengths
`J_e>=0`. Loops used below have distinct edges. At fixed frozen data the
private spins are independent Haar reference coordinates on `S^(d−1)`.
The two partition functions have interactions

    F_m(u)=sum_e J_e tau_e^m u_x^T R_e u_y + sum_x h_x·u_x.

Let `lambda` be ANY probability measure on complete vertex fields
`Q=(Q_x)∈O(d)^V`, with `Q_x h_x=h_x` almost surely if external fields
are present. It is chosen from the frozen data, not from the private spins.
All edges use marginals of the **same joint measure lambda**. Define

\[
M_e=\mathbb E_\lambda[Q_x^{\mathsf T}R_eQ_y],\qquad
C_\lambda(R,\tau)=\sum_eJ_e\|M_e-\tau_eR_e\|_{\rm op}.
\tag{MF0}
\]

Each product map `u_x -> Q_x u_x` preserves the reference measure. Apply
Jensen to `Z_1/Z_0` under the actual normalized sector-0 law, average its
lower bounds over lambda, then take the norm. Repeat under the actual
sector-1 law for `Z_0/Z_1`. In the two directions the matrices are
`tau_e M_e-R_e` and `M_e-tau_e R_e`, with equal operator norms. Therefore

\[
|\log Z_1-\log Z_0|\le C_\lambda(R,\tau).
\tag{MF0a}
\]

The law lambda need not be invariant under inversion and the maps need
not be involutions. The field-preservation condition, when relevant, is
essential. For SF1 there are no private-spin external fields.

Set `C_*(R,tau)=inf_lambda C_lambda(R,tau)`. The matrix-field image is
compact; its convex hull in `R^(|E| d^2)` is compact. Consequently the
infimum is attained. Any averaged matrix collection can be expressed by
at most `|E| d^2+1` complete frame fields: eliminate affine dependencies
among a convex representation, and use compactness to include probability
integrals. Thus arbitrary probability mixtures give no advantage over
finite mixtures of sufficiently many complete fields on a fixed graph.

## 2. MF1: the unavoidable trace deficit

For any two orthogonal matrices `O,T`,

\[
\|O-T\|_F^2=2d-2\operatorname{tr}(T^{\mathsf T}O).
\]

Taking `O=Q_x^T R_e Q_y` and `T=tau_e R_e` gives the exact identity

\[
-\operatorname{tr}\!\left[T^{\mathsf T}(M_e-T)\right]
=\tfrac12\mathbb E_\lambda\|Q_x^{\mathsf T}R_eQ_y-T\|_F^2.
\tag{MF1}
\]

Since `|tr A|<=d ||A||op` and multiplication by T preserves the norm,

\[
\boxed{
\|M_e-\tau_eR_e\|_{\rm op}
\ge\frac1{2d}\mathbb E_\lambda
\|Q_x^{\mathsf T}R_eQ_y-\tau_eR_e\|_F^2.}
\tag{MF1a}
\]

Summing with the actual nonnegative edge strengths proves

\[
C_\lambda\ge\frac1{2d}\mathbb E_\lambda E_{\tau,J}(Q),
\quad
E_{\tau,J}(Q)=\sum_eJ_e
\|Q_x^{\mathsf T}R_eQ_y-\tau_eR_e\|_F^2.
\tag{MF1b}
\]

In particular, if the averaged edge discrepancy is zero, its nonnegative
squared discrepancy is zero lambda-almost surely. On finitely many edges
with positive J, a zero-cost mixture therefore consists almost surely of
zero-cost complete fields. Mixing cannot create an exact twist-absorbing
field where none exists.

## 3. MF2: general holonomy and capacity-packed cycles

For a closed path gamma write `H_gamma=prod R_e`, with transpose on a
reversed edge, and `t_gamma=prod tau_e`. The transformed product telescopes
to `Q_r^T H_gamma Q_r`. Define

\[
d_\gamma^2=min_{Q\in O(d)}
\|Q^{\mathsf T}H_\gamma Q-t_\gamma H_\gamma\|_F^2,
\qquad
\mathcal R_\gamma=\sum_{e\in\gamma}J_e^{-1}.
\]

If any J on the path is zero, set `R_gamma=+infinity` and the corresponding
bound below to zero. Telescoping, unitary invariance of the Frobenius norm,
and weighted Cauchy–Schwarz give for each complete frame field

\[
\sum_{e\in\gamma}J_e
\|Q_x^{\mathsf T}R_eQ_y-\tau_eR_e\|_F^2
\ge\frac{d_\gamma^2}{\mathcal R_\gamma}.
\]

Hence for any collection of such cycles and nonnegative weights a_gamma
satisfying `sum_(gamma containing e) a_gamma<=1` at every edge,

\[
\boxed{
C_\lambda\ge\frac1{2d}
\sum_\gamma a_\gamma\frac{d_\gamma^2}{\mathcal R_\gamma}.}
\tag{MF2}
\]

This includes disjoint cycles. If `t_gamma=-1`, the trace alone gives
`d_gamma^2>=4(tr H_gamma)^2/d`. Thus

\[
C_\lambda\ge\frac2{d^2}
\sum_{\gamma:\,t_\gamma=-1}
a_\gamma\frac{(\operatorname{tr}H_\gamma)^2}{\mathcal R_\gamma}.
\tag{MF2a}
\]

For the actual SF1 slab, d=4, J=beta, and disjoint direction-3 winding
cycles have length N3. Using the actual left/right quaternion trace
`tr H_gamma=±4 Re(P_B) Re(P_A)`,

\[
\boxed{
C_\lambda\ge\frac{2\beta}{N_3}
\sum_{(x_0,x_1)}
\big[\operatorname{Re}P_B\operatorname{Re}P_A\big]^2.}
\tag{MF2b}
\]

This is a floor for this comparison cost. It is not a lower bound for
`|log Z_1-log Z_0|` or for the physical mass.

## 4. MF3: sharp answer on central backgrounds in the SU(2) slab

Consider the SF1 transverse torus with periods N0,N1,N3>=2 and
`V_s=N0 N1 N3`. All positive-direction edges remain distinct when a period
is two. Let `R_e=epsilon_e I_4`, epsilon_e=±1, and let tau be minus on the
direction-3 wrap edges and plus otherwise. Then

\[
\boxed{
C_*(R,\tau)
=\beta V_s\left[1-\cos\!\left(\frac\pi{N_3}\right)\right].}
\tag{MF3}
\]

**Lower bound.** Central epsilon signs disappear from every squared
defect. On one direction-3 cycle of length L, write Q_j for the frames.
For each column, the sum of squared differences with one antiperiodic
wrap is bounded below by
`lambda_L=2-2 cos(pi/L)` times its squared vertex norm. This follows by
the discrete modes `exp(i(2k+1)pi j/L)`; it applies to real vector columns
by complexifying the scalar quadratic form. Every column has vertex norm
squared L, so the sum over four columns and every transverse cycle gives

    E_tau,beta(Q) >= 4 beta lambda_L V_s.

Other-direction contributions are nonnegative. MF1b now gives the lower
bound in MF3 for every probability mixture.

**Attainment.** Fix an orthogonal complex structure J on R4,
`J^T=-J`, `J^2=-I`; left multiplication by a pure unit quaternion is one.
Use equal probability on the two GLOBAL frame fields

    Q_x^(+) = exp(pi x3 J/L),
    Q_x^(-) = exp(-pi x3 J/L).

On each direction-3 edge their averaged transformed transport is exactly
`tau_e cos(pi/L) R_e`. On every other edge it is R_e. This gives equality
in MF3. Independence of phase signs at different vertices would not give
these maps. The two fields are actual Haar-preserving SU(2)-sphere maps.

The exact equality uses the even-dimensional complex structure; the
general lower bound does not. In d=1, for example, an odd cycle of any
length has optimal mixed cost 2 beta, obtained by uniformly mixing the
location of one unsatisfied edge. For L>2 this is strictly larger than
`beta L[1-cos(pi/L)]`. Do not assert the sharp formula in all dimensions.

At comparable fixed-physical-size refinement, MF3 scales as
`(pi^2/2) beta N0 N1/N3`, hence as beta/a, not as a uniformly small
constant. It rules out that improvement for this family of pointwise
certificates. It says nothing by itself about how often such backgrounds
occur in the actual weighted Wilson law.

## 5. MF4: an open-neighborhood rather than a point-only obstruction

For fixed J,tau and the same admissible set of complete frame fields,

\[
\boxed{
|C_*(R,\tau)-C_*(R',\tau)|
\le2\sum_eJ_e\|R_e-R'_e\|_{\rm op}.}
\tag{MF4}
\]

For a fixed lambda, the difference of the averaged edge residuals is
`E Q_x^T(R_e-R'_e)Q_y-tau_e(R_e-R'_e)`, of norm at most twice the
transport difference. Apply the reverse triangle inequality and then
take the infimum in each direction. This remains true when the optimal
mixture is selected adaptively from R: the comparison reuses a candidate
mixture, not the optimizer at the other point.

In the SF1 graph there are 3 V_s edges. Thus if every transport is within
eta of a chosen central background,

\[
C_*(R,\tau)\ge
\beta V_s[1-\cos(\pi/N_3)-6\eta].
\tag{MF4a}
\]

For eta at most `[1-cos(pi/N3)]/12`, the floor is at least half of MF3.
This neighborhood narrows as N3^(-2); no uniform actual-law lower bound
for its probability is being assumed.

## 6. Adversarial controls and precise remaining gate

1. **Inconsistent edgewise maps.** On a trivial connection with an odd
   cycle, setting every averaged edge matrix to its target would give zero
   formal cost. But the target product is -I whereas every complete frame
   product telescopes to I. Such edgewise marginals have no common
   complete-field realization and are excluded by MF0.
2. **Rank-deficient relaxation.** For the existing
   `H=diag(I2,R(pi/2))`, `tr H=2`, MF2a gives a strictly positive cost
   floor on the odd cycle, even though the signed linear connection
   relaxation admits its exact rank-two zero mode. Mixtures do not pay
   the missing rank margin.
3. **Cooperative noncentral background.** The actual two-sided zero-cost
   SF2b example remains allowed. The relevant odd-cycle holonomies have
   the required conjugacy/sign compatibility, so the trace obstruction
   vanishes. MF3 applies to central backgrounds, not to all Wilson fields.
4. **Scope of maps.** The theorem concerns vertexwise linear orthogonal
   Haar maps chosen from frozen data and their probability mixtures. It
   does not rule out nonlinear maps, changing retained variables, joint
   vertex permutations outside this ansatz, or a signed common-law
   cancellation before the absolute conditional estimate.
5. **Source law.** The scalar certificate `E_common tanh(C_lambda/2)`
   cannot be made smaller than `p tanh(c/2)` if a set of common-law mass p
   has `C_*>=c`. This is a lower bound on that upper-certificate family,
   not a lower bound on |b|. Actual signed biases on different backgrounds
   may cancel; that is an alternative input, not a consequence of this
   deterministic argument.
6. **Abelian control.** MF1–MF4 are orthogonal-map statements. In the
   natural real two-dimensional U(1) spin embedding, the same flat-cycle
   inverse-phase construction attains the analogous formula. This cost
   obstruction is not itself a non-Abelian source of a physical gap. The
   useful non-Abelian input, if any, must enter the actual holonomy/class
   distribution or a more effective comparison on that distribution.

**Next input:** work with the actual common law proportional to the frozen
exterior weight times `Z0+Z1`. Prove usable phase/axis and rank statistics
at a fixed coarse physical scale, or preserve signed topological-class
cancellation. Unlimited convexification at the bare slab level is now an
explicitly rejected shortcut.

## Checks and evidence scope

`mixed_frame_checks.py` uses exact fractions for trace identities,
weighted holonomy energy bounds, incompatible edgewise targets, the d=1
countercontrol and the d=4 period-two attaining mixture. It also checks
the displayed inverse-phase construction at further lengths using ordinary
floating trigonometry, clearly labelled a numerical diagnostic. It does
not sample the Wilson measure or certify the frequency of central fields.
See `MIXED-FRAME-CHECKS.json` for the executed output.
