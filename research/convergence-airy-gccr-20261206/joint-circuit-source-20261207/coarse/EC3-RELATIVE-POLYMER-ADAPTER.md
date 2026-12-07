# EC3 — A winding-rooted scalar adapter for the complete signed coarse action

Date: 2026-12-07. Base: `381d76408692ff6cf1a804bfe19ef8db49d34b57`.
Gate: `P1-ACTUAL-RANDOM-COARSE-CIRCUIT`.
Status: **PROVED-DRAFT** as an abstract/fixed-slab theorem; application
to a physical Wilson RG output is **CONDITIONAL / OPEN**.

## Trigger and source reading

EC2's exact connected support expansion includes the mixed collision,
but an absolute wire bound charges the full volume and does not control
the relative scalar. Fernández–Procacci, *Cluster Expansion for Abstract
Polymer Models. New Bounds from an Old Approach*, equations (2.6)–(2.15),
Theorem 1, and §4's Penrose partition identity/tree recursion were read.
The operation is a rooted derivative bound for log partition functions
of a signed/complex hard-core polymer gas. The new return below applies
it to the exact twist supports, not to a normalized affinity.

Primary source: https://doi.org/10.1007/s00220-007-0279-2
Accessible original PDF:
https://webspace.science.uu.nl/~ferna107/papers/ferpro07.pdf

## EC3.1 — Rooted winding theorem

Use EC2's exact support activities on the transverse torus, with
incompatibility defined by vertex intersection. More generally an exact
coarse representation may be supplied in the form

`Z_h=e^(C_h) Xi(z(h))`,

where *all* center-sensitive scalar terms are in C_h or the activities;
none has been omitted. Let `rho_gamma>=max_h |z_gamma(h)|` and let
`m_gamma` be a nonnegative support length. Suppose:

1. Changing the spatial twist affects only a set M of activities.
   Every gamma in M has `m_gamma>=L`, and contains a vertex of a specified
   cut Sigma. In the original nearest-neighbor slab one may take
   `m_gamma=|E_gamma|`, `L=N3`, and `|Sigma|=N0 N1`.
2. For some kappa>0 and positive mu_gamma the *weighted* activities
   `rho^k_gamma=e^(kappa m_gamma) rho_gamma` satisfy the
   Fernández–Procacci condition

   `rho^k_gamma Xi_(N*_gamma)(mu) <= mu_gamma`.

   Here Xi_(N*) sums all mutually compatible subfamilies of polymers
   incompatible with gamma, including the empty family. Self-exclusion
   is included. It is an explicit finite polynomial for any finite
   truncation, with the remaining families requiring a certified tail.
3. `sup_x sum_(gamma contains x) mu_gamma <= B`.

Then the original class scalar obeys

```
| log(Z_1/Z_0) - (C_1-C_0) | <= 2 B |Sigma| exp(-kappa L).       (EC3)
```

The same bound holds when the other center labels are fixed. Care is
needed when the background is subsequently integrated: Delta C(R) is
not generally a constant. Write delta for the uniform right side and
let pi_0 be the normalized actual class-zero exterior law, including
the same source and static label weights. Then the legal outer formula is

`exp(-delta) E_(pi_0) exp(Delta C(R)) <= Z_1,total/Z_0,total`
` <= exp(delta) E_(pi_0) exp(Delta C(R))`.

Only when Delta C is constant may it be moved outside. Alternatively
`|Delta C(R)|<=c_*` gives `|F_total|<=c_*+delta`. If the right side is
background-dependent, the two expectations contain
`exp(Delta C(R)-delta(R))` and `exp(Delta C(R)+delta(R))` respectively.
This also handles a common positive sum over the other labels.
Label-dependent outer weights must be paid separately.

Proof: omit identically zero activities before writing a quotient by
rho. The logarithm is the analytic branch normalized by log Xi=0 at
zero activities; at the positive real original endpoints it is the
ordinary real logarithm. The FP theorem gives a nonzero polymer partition function and
the absolute rooted derivative bound

`|partial_(z_gamma) log Xi| <= mu_gamma/rho^k_gamma`

for every activity vector dominated by rho^k. Interpolate each activity
linearly between its two endpoint values. The segment is dominated by
rho, hence by rho^k. Only gamma in M changes, with
`|Delta z_gamma|<=2 rho_gamma`. Integrate the logarithmic derivative to
obtain `2 sum_(gamma in M) exp(-kappa m_gamma) mu_gamma`.
Root each changed support on Sigma and use the two remaining
hypotheses. This argument treats the denominator by the same rooted
expansion as the numerator. It does not subtract two uncontrolled bulk
free energies. The interpolation is an activity-space proof device;
it is not being used as a physical Fisher-information path.

## A simpler local sufficient criterion and an exact calibration

A convenient sufficient specialization is

`sup_x sum_(gamma contains x) rho_gamma exp(|V_gamma|+kappa m_gamma)<=1`.

Choose `mu_gamma=rho_gamma exp(|V_gamma|+kappa m_gamma)`. The usual KP
criterion implies the FP criterion and gives B<=1. All mixed/overlap
polymers are charged by this sum. If a reference budget is at most
`1-epsilon` and the additional exact-activity envelope costs at most
epsilon in the same weighted norm, the complete action still passes.
This is a way of paying the center-odd remainder, not declaring it
center-blind. The support grading and the scalar must survive the
approximation as stated.

For the original no-field Haar slab a very conservative deterministic
envelope is `rho_gamma=prod_(e in gamma) q(J_e)`, where
`q(J)=exp(J)/Z4(J)-1`. This is the supremum norm of the normalized edge
factor. Indeed Z4(J)<=cosh(J), so the positive endpoint deviation is
at least the negative one. At maximum degree Delta, the number of
connected m-edge supports containing a fixed vertex is at most
`Delta^(2m)`: choose a deterministic Euler walk of the doubled connected
support; the visited edges recover the support. There are no one-edge
nonzero polymers by EC2's leaf cancellation, and `|V_gamma|<=m+1`.
Consequently the local norm is at most

`e x^2/(1-x)`, `x=Delta^2 exp(1+kappa) q(J_max)`, provided x<1.

For `Delta=6`, `J_max=1/500`, `kappa=log 2`, use
`q(J)<=exp(J)-1<=1/499` and `e<11/4`. Then

`x<=198/499`, `e x^2/(1-x)<=107811/150199<1`.

This exact rational acceptance is only a calibration of the complete
signed-polymer adapter. It is far weaker as a bare-coupling estimate
than ETD15's .343 AC-Haar gate, which remains the preferred numerical
window. Its purpose is to make every generated mixed term and the
relative scalar auditable. It is not a new physical critical coupling.

The compatibility-sensitive FP condition can be much sharper than this
crude specialization. For a finite family of mutually incompatible
polymers, `s=sum rho^k<1` is enough: take
`mu_gamma=rho^k_gamma/(1-s)` and the FP inequalities are equalities.
This recovers the exact nonzero disk for `Xi=1+sum z_gamma`; KP would
give only s<=1/e with a common optimized weight. The checker verifies
these finite polynomial relations exactly; that algebra check is not
an additional research cycle or a Wilson numerical certificate.

## Mandatory scalar, source, and U(1) guards

For the exact EC2 Haar normalization C_h is independent of the labels,
so its difference is truly zero. A proposed physical RG output may
instead have a pure marked scalar; with all activities zero and
`C_1-C_0=M`, every polymer criterion is vacuous while the relative
scalar is M. That missing term cannot be removed by normalization.

An arbitrary internal source or a strong center-even background need
not preserve product Haar or the zero-leaf property. Its exact
conditional factors must enter the activities or a separately proved
source-relative comparison. The word "adjoint" alone does not pay
this price. Pointwise uniformity over fixed R permits common positive
exterior reweighting only after the conditional estimates are proved.

The same small-activity argument works for O(2)/U(1). Thus this theorem
is deliberately not the sought non-Abelian UV-to-IR input. The new
physical obligation is an actual source/label-preserving coarse action
whose complete *winding* activity envelope and C_1-C_0 satisfy the
displayed bounds. No such weak-coupling entry is proved here. Physical
P1, P2, P3 and the mass gap remain OPEN.
