# WS1: a positive sewn exterior does not retain unweighted Haar attenuation

Baseline 15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9. Status PROVED-DRAFT.
This is the first actual ETD loop in this workstream. It targets the
RW2 coefficient c_omega <f_omega,W f_omega> under the actual common
exterior, rather than an independent Haar replacement.

## Trigger and retrieved mechanism

Attempt: use SU(2) Schur orthogonality to insert a universal factor for
each non-Abelian wire. Obstacle: the relevant scalar product contains W,
and reflection positivity does not make it a Haar scalar product.

Retrieved and read: Benassi–Ueltschi, arXiv:1807.06564v4, section 6 and
Proposition 6.1 (sphere/wire representation); Sheng-Chi Liu/Jakob Streipel,
Lecture Notes in Lie Groups, sections 25.1–25.3, Corollary VI.8 and its
averaging-intertwiner proof. The exact Haar measure is a hypothesis of
the orthogonality proof. Distill: preserve the quadratic form and audit
its law, rather than transport its conclusion to a different inner product.
Public links and exact reading scopes are consolidated in SOURCE-LEDGER.md.

## A strict finite countercontrol

Write x(U)=Re Tr(U)/2 on probability Haar SU(2), so x has density
2 sqrt(1-x^2)/pi on [-1,1], E x=0 and E x^2=1/4.
For an integer m>=1 set

    phi_m(U)=(1+x(U))^m/Z_m,    Z_m=E_Haar(1+x)^m,
    W_m(U,V)=phi_m(U)phi_m(V)+phi_m(-U)phi_m(-V)+2/m.

This continuous kernel is strictly positive at every (U,V), positive
semidefinite as an operator, invariant under conjugation in either
argument, and satisfies W_m(-U,-V)=W_m(U,V), hence commutes with center
translation. These are precisely the structural properties that might
have been expected to protect a Haar attenuation argument.

Nevertheless, for f=x,

    <f,W_m f>/<1,W_m 1> = [m/(m+3)]^2/(1+1/m) -> 1.

Proof: y=(1+x)/2 has the Beta(3/2,3/2) density. Multiplication by
(1+x)^m changes it to Beta(m+3/2,3/2), whose x mean is m/(m+3).
The constant kernel contributes zero to the odd numerator. Both rank-one
terms contribute the square of this mean, while their denominator is 2.
The extra constant kernel contributes 2/m to the denominator. This proves
the displayed ratio. In particular m=8 gives 512/1089>1/4.

Therefore there is no universal factor c<1 implied solely by PSD,
nonnegative kernel, conjugation invariance and center commutation. In
particular the unweighted Haar value 1/4 does not control the normalized
sewn quadratic form. This is an exact structural countercontrol, not a
claim that W_m equals the actual isotropic Wilson exterior.

## Repair and return to the physical gate

For the actual RW2 exterior retain

    q_omega=<f_omega,W f_omega>/<1,W1>.

Since W is PSD and pointwise nonnegative and |f_omega|<=1,
0<=q_omega<=1. The actual even/odd sum still contains the SAME q_omega
and all c_omega. An unweighted Haar norm cannot replace q_omega.

The extra Wilson property available for the next attack is locality:
after restoring exterior links and discrete twist bits, the conditional
law of one unintegrated link has an explicit linear quaternion field.
This property is absent from the arbitrary W_m counterfamily. WS2 must
use that conditional law and pay conflicts between selected links.

## Evidence boundary

The finite polynomial identities and the m=8 countercontrol are checked
using exact Haar moments in verify_wire_screening.py. No continuum
conclusion, actual ensemble probability or new external-model session
is asserted. This is a new no-go for a proposed extension of Haar
orthogonality to the sewn law, with a specific legal next attack.
