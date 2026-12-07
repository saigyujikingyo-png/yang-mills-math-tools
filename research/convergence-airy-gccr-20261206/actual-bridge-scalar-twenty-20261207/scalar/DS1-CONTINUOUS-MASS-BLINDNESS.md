# DS1 — Complete continuous score equations leave a discrete mass freedom

Base 3a0d90b410aa1aaace9a0d27b4ded1c3bf09dc07. PROVED-DRAFT.
Gate P1-RELATIVE-PHYSICAL-CLASS-SCALAR. Physical gap OPEN.

## Frozen actual object

On a finite periodic Wilson lattice let M=SU(2)^E with normalized product
Haar measure dU. Fix every background, geometry and source. For m=0,1 let

    w_m(U)=W_m(U) exp(beta sum_p eta_m(p) (tr U_p)/2)>0,
    Z_m=integral w_m dU,  mu_m=w_m dU/Z_m.

Here W_m may be the same specified source written in different mark charts;
its derivative may not be omitted. Initially take smooth strictly positive
sources. The unnormalized form extends to differentiable nonnegative ones
without dividing by W. Non-smooth restrictions require boundary terms.

For each invariant link vector field X define

    T_m,X f = X f + f X log w_m.

Haar integration by parts gives E_mu_m T_m,X f=0. Equivalently the reversible
diffusion L_m=(1/2)sum_X[X^2+(X log w_m)X] has E_mu_m L_m f=0.

## Theorem DS1.1 — mass freedom, even with complete moments

For every theta in [0,1], the positive probability

    pi_theta(dm,dU)
      =theta delta_0(dm) mu_0(dU)+(1-theta)delta_1(dm)mu_1(dU)

satisfies every label-resolved continuous score/stationarity identity and
every Hermitian moment positivity condition. Its class bias is 2theta-1.
This remains true for the infinite family of continuous test functions.
Thus these identities and positivity alone cannot certify a nontrivial
universal class-bias bound. The actual target is the ONE member with
theta=Z_0/(Z_0+Z_1), fixed by the common Haar base; that condition has not
been enforced merely by deriving within-sector score equations.

Proof: multiply each normalized identity by its positive sector weight.
For any finite family F_i(m,U), the moment matrix is a convex combination
of the two positive Gram matrices integral F_i^* F_j dmu_m. Hence it stays
positive for all theta. The label indicator is untouched by every X.
This is a statement about the constraint system, not ambiguity of the
original finite Wilson integral.

If a sectorwise RP cone is included and each sector satisfies that SAME
cone, its convex mixture also does. We do not claim arbitrary twisted
sectors share all the RP hypotheses. Adding independent prior/cross-sector
constraints can of course remove the freedom; DS1 does not rule them out.

## Exact finite control

For one SU(2) variable write x=(tr U)/2. Haar marginal is the semicircle
law (2/pi)sqrt(1-x^2)dx; H_(2k)=Catalan(k)/4^k, H_(2k+1)=0.
Take w_m=1+(-1)^m c x, 0<c<1, so the actual Z_0=Z_1=1.
The continuous weighted generator identity for f=x^n is

    integral [(1+s c x)((1-x^2)f''-3x f')
                +s c(1-x^2)f'] dH=0,  s=(-1)^m.

It holds after arbitrary unequal mixing of the two sectors. Exact rational
polynomial integration and moment Gram minors certify finite controls in
ds_checks.py. These polynomial controls demonstrate the logical obstruction;
the theorem above applies directly to the original Wilson exponent.

## Source mechanism and return

Primary read: Kazakov–Zheng, arXiv:2404.16925v2, Section2.3 Eqs20–29
(Wilson action, invariant-link variation, homogeneous averaged loop
equations), AppendixB Eqs87–89 (under-the-integral variation), and the
positivity construction in Section3. The versionless PDF returned v4;
the displayed HTML used v2 and is explicitly recorded.

https://arxiv.org/html/2404.16925v2
https://arxiv.org/pdf/2404.16925

The primary source develops useful finite-N loop bootstrap. The new
discrete-mass scope theorem is our elementary direct-sum argument, not a
claimed error in that paper. SciSpace was discovery metadata only.

## Next obstruction

Need a constraint that connects m=0 and m=1 with their ORIGINAL
unnormalized densities. Exponential reweighting provides one but has a
seam-area cost; seek a bounded cross-sector identity with explicit
denominator and source accounting.
