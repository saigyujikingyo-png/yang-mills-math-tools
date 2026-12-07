# EC2 / EC3 cold review — scoped pass with mandatory final guards

Date: 2026-12-07.
Reviewer: joint_direction_cycles sibling agent.
Author: exact_coarse_cycles sibling agent.
Research base: 381d76408692ff6cf1a804bfe19ef8db49d34b57.
Accounting: **0 new ETD cycles**. This is a separate cold review within
the current agent team, not Fable, an external human audit, or Lean replay.
The frozen JD1–JD3 files were not changed.

## Verdict

**SCOPED PASS** for EC2's exact finite conditional constructions and
EC3's explicitly conditional rooted-polymer theorem, applying only to
the final text that includes all three corrections:

1. The background-dependent scalar difference \(\Delta C(R)\) remains
   inside the actual class-zero exterior expectation.
2. The logarithm in the signed/complex polymer domain is the analytic
   branch normalized to zero at zero activities.
3. Identically zero activities are removed before a quotient by their
   envelope \(\rho_\gamma\) is written.

At the first review these clarifications were being added by the author.
They are present in the version independently read and hashed below.
If an integration drops them, this scoped pass does not transfer to that
shortened statement. Outer ordered inequalities apply to the original
positive physical representation with real scalar \(C_h(R)\); the
abstract complex theorem alone does not order complex exponentials.

The results do not show an isotropic Wilson RG output entering the
criterion and do not close physical P1, P2, P3 or the mass gap.

## Texts reviewed and frozen versions

Read in full:

- EC2-CONNECTED-COLLISIONS.md,
  SHA-256
  2f5d6dd4a6141c4c3b9ab6de746fad0bbde1957dc8556c9e120f3b0f910c4b2b.
- EC3-RELATIVE-POLYMER-ADAPTER.md,
  SHA-256
  f42f8d3bf477f1b85f827b316b01cc079eec50412edfbb38631ab4b784083d93.
- Author checks.py and CHECKS.json; their hashes are recorded in
  REVIEW-EC-CHECKS.json alongside the independent calculations.

Source directory:
/workspace/scratch/1b8bce5f82c8/exact-coarse-work.

Review and independent checker directory:
/workspace/scratch/1b8bce5f82c8/joint-circuit-integration.

## EC2.1 — Connected collision coefficient

After integrating the six degree-two vertices, the multilinear moment is
\[
4^{-6}\mathbb E_{S^3}(u^\top H u)(u^\top K u)
=\frac{\operatorname{tr}H\operatorname{tr}K+
       \operatorname{tr}(HK)+\operatorname{tr}(HK^\top)}
       {24\,4^6}.
\]
Subtracting the product of individual loop moments yields
\[
c_{CD}
=\frac{2\operatorname{tr}(HK)+2\operatorname{tr}(HK^\top)
       -\operatorname{tr}H\operatorname{tr}K}{3\,4^8}.
\]
For \(H=K=\operatorname{diag}(1,1,-1,-1)\) this is \(1/12288\);
for \(K=-H\) it changes sign. For \(H=K=I\) it vanishes.
The cumulant subtraction is complete: the only proper nonempty leafless
edge subsets are the two full individual cycles.

The author correctly keeps this as a mixed-label scalar. Vanishing
individual loop responses do not make the collision center-blind.

## EC2.2 — Full-spin law and six certified intervals

The kernel normalization
\[
\lambda_l=I_{l+1}(J)/I_1(J),\qquad
T_J^p(u,sDu)/Z_4(J)^p
 =\sum_{l\ge0}(l+1)\lambda_l^p U_l(sx),
\quad x=u^\top Du,
\]
is correct. Under \(S^3\) Haar, \(x\) is uniform on \([-1,1]\).
The uniform-\(x\) Gram matrix is zero between opposite parities and
\[
G_{lm}=\sum_{j=0}^{\min(l,m)}\frac1{l+m-2j+1}
\]
within one parity. Its entries are positive. Thus the odd–odd
contribution is strictly positive for \(J>0\), also for unequal loop
lengths. The strict \(B<A\) inequality follows from products of positive
cross-sign kernels, without a spin truncation.

I independently reconstructed all six intervals using direct positive
Bessel series with 43 terms, harmonics through \(l=18\), outward
coefficient rounding at denominator \(10^{50}\), and a different
tail bound using
\[
\lambda_l\le\frac{(J/2)^l}{(l+1)!}
\exp\!\left(\frac{J^2}{4(l+2)}\right).
\]
Separate rational bounds for the even and odd bilinear Gram forms yield
an independent interval entirely inside each author's interval:

| Lengths | \(J\) | Author certified interval | Independent check |
|---|---:|---|---|
| \(4+4\) | \(1/2\) | \([0.000000292725,\ 0.000000292726]\) | contained |
| \(4+4\) | \(1\) | \([0.000059086739,\ 0.000059086740]\) | contained |
| \(4+4\) | \(2\) | \([0.006601858118,\ 0.006601858119]\) | contained |
| \(2+6\) | \(1/2\) | \([0.000000292700,\ 0.000000292701]\) | contained |
| \(2+6\) | \(1\) | \([0.000059015407,\ 0.000059015408]\) | contained |
| \(2+6\) | \(2\) | \([0.006517581052,\ 0.006517581053]\) | contained |

All containment tests use Fraction arithmetic. Decimal midpoints and
widths in the review log are displays, not acceptance tests. No MC is
used, and all omitted harmonics are paid.

## EC2.3 — The \(2+6\), \(10+11=01\) collision survives neutrality

On the period-two transverse graph, each positive bond is identified by
(starting vertex, coordinate direction). This keeps the two parallel
bonds between neighboring vertices distinct.

The author's cycles
\[
C:\ 000\to100\to000,
\]
\[
D:\ 000\to010\to110\to111\to011\to001\to000
\]
contain two and six distinct positive bonds. They share no edge and
meet only at \(000\). Positive seam crossings give
\[
(w_0,w_3)(C)=(1,0),\qquad (w_0,w_3)(D)=(1,1).
\]
With the two seam labels \(k,m\),
\[
s=(-1)^k,\qquad t=(-1)^{k+m},\qquad st=(-1)^m.
\]
Consequently
\[
Z(k,m)=A+(-1)^mB,\qquad
\sum_{k=0}^1Z(k,m)=2A+2(-1)^mB.
\]
The stated temporal neutral projection retains the mixed term, with
spatial imbalance
\[
\frac{Z_{\mathrm n,0}-Z_{\mathrm n,1}}
     {Z_{\mathrm n,0}+Z_{\mathrm n,1}}=\frac BA>0.
\]
This is exactly the pair-witness parity arithmetic retained by AC-TYPED.

The independent checker exhausts all proper nonempty edge subsets of
this \(2+6\) graph. Only masks \(3\) and \(252\), the two complete
individual cycles, are leafless. There are six degree-two vertices,
so the leading connected coefficient remains \(1/12288\).

**Scope guard:** this certifies the two-label temporal-neutral operation
of the stated anisotropic conditional slab at fixed genuine exterior
transports. It does not assert the same imbalance after adding inactive
couplings, replacing the exterior by the isotropic Gibbs law, or
performing additional unspecified label projections.

**Independent of JD:** JD3 excludes period-two circuits from its strict
angular-occupation gain because the two neighboring white slots may be
one variable. EC2 computes that correlated law exactly. Its \(2+6\)
example is not an application of the JD period-at-least-four theorem.

## EC2.4 — Exact support-polymer normalization

The normalized edge factor
\[
f_e=\exp(J_e\epsilon_eu_x^\top R_eu_y)/Z_4(J_e)-1
\]
integrates to zero in either endpoint at fixed other endpoint.
Leaf cancellation and vertex-disjoint connected-support factorization
are therefore valid for the stated no-field Haar slab.
The common factor \(\prod_eZ_4(J_e)\) is independent of transports
and every center label, so its relative cancellation is legal.

A nonzero support has minimum degree at least two; it need not be a
single circuit. The figure-eight is one support. A twist cocycle that
restricts to a coboundary on a support can be removed by a vertex
center change, preserving its activity. An arbitrary internal source
need not preserve these facts and must be carried separately, as the
author explicitly requires.

## EC3 — Rooted scalar and compulsory outer expectation

Under the stated FP condition, the rooted logarithmic derivative and
linear activity interpolation give
\[
\left|\log\frac{Z_1}{Z_0}-\Delta C\right|
\le2\sum_{\gamma\in M}e^{-\kappa m_\gamma}\mu_\gamma
\le2B|\Sigma|e^{-\kappa L}.
\]
Every changed support is charged on the winding cut, and the denominator
is controlled by the same expansion. The local KP specialization and
mutually-incompatible FP example are consistent.

The conservative calibration independently agrees:
\[
x\le198/499,\qquad
\frac{11}{4}\frac{x^2}{1-x}
=\frac{107811}{150199}<1.
\]
This is a calibration of the complete signed-support adapter at very
small coupling, not an improvement over AC-Haar's numerical window.

For a background-dependent \(\Delta C(R)\), let \(\pi_0\) be the actual
class-zero exterior law, including common source/static-label weights.
With uniform conditional error \(\delta\), the legal formula is
\[
e^{-\delta}\mathbb E_{\pi_0}e^{\Delta C(R)}
\le\frac{Z_{1,\mathrm{total}}}{Z_{0,\mathrm{total}}}
\le e^\delta\mathbb E_{\pi_0}e^{\Delta C(R)}.
\]
For variable conditional error, use expectations of
\(\exp(\Delta C(R)-\delta(R))\) and
\(\exp(\Delta C(R)+\delta(R))\) separately.
Moving \(\Delta C(R)\) outside needs constancy; replacing it by a
deterministic bound needs a proved uniform bound. Changes of the
outside weights incur a separate price.

The final text now also fixes the analytic logarithm at zero activities
and omits zero-envelope activities before division. All three guards
are mandatory for this scoped pass.

## Reproduction and disposition

Run:

    OPENBLAS_NUM_THREADS=1 python review_ec_checks.py > REVIEW-EC-CHECKS.json

The independent checker executed successfully and records author file
hashes, six rational interval-containment assertions, directed
period-two seam grades, neutral projection coefficients, proper
leafless supports, and presence of the three EC3 final guards.

No blocking mathematical error remains within the reviewed scope.
Physical coarse-action entry and all mass-gap gates remain OPEN.

