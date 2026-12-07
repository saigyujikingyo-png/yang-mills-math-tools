# HS1 — Twist-covariant local sources retain the complement circuit

2026-12-07. Baseline `7de8affd7c2d737a21c5365babd26f9e0e21b5d0`. Gate P1-POSITIVE-HEAT-NETWORK. **PROVED-DRAFT**; exact finite checks are separate. No physical mass gap claim.

## Trigger, retrieval, return

The inherited ES3/R9 counterexample has a positive, globally center-neutral raw source on a marked edge and gives 11/86 instead of the source-free 1/256. Its already proved general Fourier-current identity does not identify which *physical* local sources admit long-complement screening. We triggered source-law ETD before retrieval (HS1-TRIGGER.json).

Primary read: Gaiotto–Kapustin–Seiberg–Willett, *Generalized Global Symmetries*, arXiv:1412.5148v2 (10 January 2015), §3 equations (3.2)–(3.4), printed pp.12–13, and Appendix C equations (C.3),(C.6),(C.7),(C.14), printed pp.64–66. The imported operation is to transform a charged observable together with a relocated background defect. Neither the phase discussion nor a continuum theorem is imported. The following finite Wilson/heat result is proved directly.

## 1. The explicit admissible source class

Let a=(k,m) be the original two center labels; retain any other labels, endpoints, clock values and projective variables in R. On a finite core graph write the corrected edge signs

    x_e = (-1)^(a·tau_e) sigma_u sigma_v,  tau_e in F2^2.

At fixed R the actual positive heat factors have the form c_e(R)[1+theta_e(R)x_e], with |theta_e|<1. They are exact factors, with all c_e retained. Wilson factors have the same sign decomposition with theta_e=tanh(beta w_e).

For an edge set S, a **corrected S-source** is an originally specified nonnegative family

    W_a(sigma;R)=Phi_R((x_e)_(e in S)),

not identically zero on the attained sign configurations. There is no amplitude, regularity, or Walsh-l1 bound on Phi. This is a condition on the actual prescribed observable; it is not permission to replace an arbitrary raw W by this family.

On the original lattice, background B_a and link-center relocation lambda transform as U_e -> (-1)^lambda_e U_e, B_a -> B_a+delta lambda. Hence (-1)^B_a(p) Re Tr(U_p)/2 is unchanged. Nonnegative functions of these corrected local plaquette traces are concrete members. A raw observable supported in a region where both compared background representatives vanish can have this extension without changing its value there. A raw observable intersecting a fixed seam need not have it. Positivity, ordinary gauge invariance, or global center neutrality alone is insufficient. No positive-time support is changed by this bookkeeping; proving density/coverage of the physical spectral source algebra remains a separate gate. A reflection product is not automatically a nonnegative pointwise source, and no RP assertion is made here.

## 2. Relative-support theorem (all labels retained)

Expand Phi on its finite cube, Phi(x_S)=sum_(F subset S) phi_F product_(e in F)x_e. Thus its source Fourier support is contained in

    {(partial F, t(F)): F subset S},  t(F)=sum_(e in F)tau_e.

Combining with the inherited exact current ledger, a contribution to the label character r requires an action current J and a source support F subset S such that

    C=J triangle F is closed, and t(C)=r.                  (HS1.1)

This is a support statement, not an absolute-value estimate. It shows exactly where a corrected local source can reroute a nontrivial current. In particular it cannot replace the entire nontrivial cycle by a local open path unless its declared support supplies the missing portion. In a general graph, cancellations and the actual class denominator remain; no claim that all phi_F are positive is needed or valid.

## 3. New positive complement bound on a genuine circuit

Suppose the core graph is a simple ring E, with v=t(E) nonzero, and S is any proper subset. All other factors in this conditional sign integral are sign-independent and identical in the compared labels. The map sigma -> x has multiplicity two onto the signs satisfying product_E x=(-1)^(a·v). Consequently

    Z_a = A [1+(-1)^(a·v) L_(E\S) M_S],                 (HS1.2)
    L_(E\S)=product_(e notin S)theta_e,
    M_S=E_(Q_S)[product_(e in S)x_e],
    Q_S(x_S) proportional to Phi_R(x_S) product_(e in S)(1+theta_e x_e).

A is the actual common scalar from product c_e and the positive sum defining Q_S; it is not set to one. Uniform label averaging selects only characters 0 and v. The relative v-character obeys

    |b_v[W]| <= product_(e notin S)|theta_e|.             (HS1.3)

Proof: insert 1{product_E x=s}=(1+s product_E x)/2 and sum the complement signs independently. Positivity of Q_S gives |M_S|<=1. This is exact finite integration, not a replacement of the projective/core law by independent Haar. After integrating R, b_v is the actual A-weighted average of L M. If exterior factors have additional label dependence, keep that dependence explicitly; (HS1.2) cannot cancel it.

For the previous four-cycle geometry, theta_*=1/4 on the marked edge and L=(1/4)^3 on its complement. For the *corrected* source

    W_m=1+epsilon(-1)^m sigma_0 sigma_3,

one gets

    b_corrected = L (theta_*+epsilon)/(1+epsilon theta_*).

At epsilon=1/2 this is 1/96, bounded by 1/64. The old raw source remains 11/86. The different results concern different specified families when the source crosses the original seam; they are not an improvement for that fixed raw source.

## 4. What this changes and what it leaves open

This result replaces the all-source closed-circuit mistake by an executable local-source contract and an amplitude-free complement bound. It remains valid under positive source patches that are arbitrarily strong. It applies equally to a Z2 parity reduction of U(1); therefore it supplies no non-Abelian infrared input by itself. Its next obstacle is exact private integration with actual transverse weights: the complement edges are not an unconstrained free series in four dimensions. HS2 will keep arbitrary center-even site factors inside that series and test whether a source-patch sewing bound survives. Mixed/center-odd side fields are explicitly deferred to HS3.
