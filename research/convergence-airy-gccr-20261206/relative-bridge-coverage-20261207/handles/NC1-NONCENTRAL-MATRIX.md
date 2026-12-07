# NC1 — Noncentral handle matrices with a dimension-uniform two-arm estimate

**Status:** PROVED-DRAFT; the separately executed rational tail arithmetic is EXACT-FINITE-CERTIFICATE. Physical handle realization is OPEN.
Frozen repository head: `46e71df7fa4911b84a6ff346eccd738662285e98`.

## Trigger and source operation

The trigger was written before retrieval in `NC1-trigger.json`. HH3's trace sandwich does not make a conditional noncentral commutator matrix scalar. Converting its Hilbert–Schmidt residual directly to operator norm gives a dimension factor and cannot be inserted into a full-spin product. We returned to primary compact-group matrix orthogonality and convolution, rather than multiplying traces.

Actually read: Yiannis Sakellaridis, *Representations of compact groups*, §§3–5, especially Lemma4.1, Theorem4.2 and Theorem5.1, university-hosted PDF <https://math.jhu.edu/~sakellar/automorphic-files/representations-compact.pdf>; and Aniello–Kossakowski–Marmo–Ventriglia, *Brownian motion on Lie groups and open quantum systems*, arXiv:1002.3507v1 §4, <https://arxiv.org/pdf/1002.3507>. The latter reopening succeeded without the version suffix after the versioned URL returned an access error. The source operations are Haar averaging, matrix Fourier multiplication under independent convolution, and probability-unitary contraction. The estimates below are our derivation, not a theorem quoted from either source.

## NC1.1 — A full matrix bound without centrality

Use probability Haar on SU(2). Let A and B be **independent** with probability densities p_A,p_B. They need not be central, inversion symmetric or identical. Set

\[
p_A^+(a)=\tfrac12[p_A(a)+p_A(-a)]=1+r_A(a),\qquad
p_B^+(b)=1+r_B(b),\quad
\|r_A\|_2\le\epsilon_A,\quad\|r_B\|_2\le\epsilon_B.
\]

For the d-dimensional unitary irrep D_d define the entire matrix
`M_d=E D_d(ABA^{-1}B^{-1})`. For every d≥1,

\[
\boxed{\|M_d-I_d/d^2\|_{op}
 \le(\epsilon_A+\epsilon_B)/d+\epsilon_A\epsilon_B.}\tag{NC1.1}
\]

Consequently

\[
\|M_d\|_{op}\le
\min\{1,(1/d+\epsilon_A)(1/d+\epsilon_B)\}.\tag{NC1.2}
\]

**Proof.** The commutator matrix is unchanged when either arm is multiplied by −I, so replace each density by its even part. Expand `(1+r_A)(1+r_B)`. Double Haar averaging is `I_d/d²` by Schur orthogonality. Haar averaging B alone gives

\[
\int D_d(ABA^{-1}B^{-1})\,db
   =\overline{\chi_d(A)}D_d(A)/d.
\]

Thus the A-only residual has norm at most
`d^{-1}∫|r_A||χ_d| ≤ ε_A/d`, because `||χ_d||₂=1`; the B-only residual is analogous. The double residual is bounded by `||r_A||₁||r_B||₁≤ε_A ε_B`, since every integrand is unitary. No scalar-matrix assertion has been made. The additional bound1 follows by averaging unitaries. □

This proof works for any compact group and any irreducible representation with the appropriate center-blind arm density. Its SU(2) advantage here is that every nontrivial irrep has d≥2. For U(1), d=1 and every commutator is exactly1; the estimate gives no contraction.

## NC1.2 — Uniform heat smoothing about arbitrary centers

Let `A=X a`, `B=Y b`, where a,b are arbitrary fixed SU(2) elements and independent X,Y have normalized heat laws H_s,H_t for the unit-S³ generator Δ/2. Left/right placement is immaterial for the following norm. Define

\[
E(s)^2=\sum_{\ell\ge1}(2\ell+1)^2
                e^{-4\ell(\ell+1)s}.\tag{NC1.3}
\]

Translation preserves Haar L² norm, and the even heat expansion contains only integer spins. Therefore `ε_A=E(s), ε_B=E(t)` independently of a,b. The same upper bound holds when either fixed center is replaced by an independent probability mixture, by Minkowski. No heat evolution of an actual Wilson arm has been assumed.

At s=t=1, the rational checker proves

\[
E(1)<11/200,\qquad
\rho:=(1/2+11/200)^2=(111/200)^2<1.\tag{NC1.4}
\]

It bounds the **infinite** sum in (NC1.3) using `exp(-8)<1/2980`, whose reciprocal is certified by a finite positive Taylor sum, followed by a geometric tail. Consequently every d≥2 obeys `||M_d||op≤ρ`, uniformly in both arm centers. Unlike HH3, this claim remains valid when the coefficient is a genuinely nonscalar matrix.

## NC1.3 — Independent full-matrix handles and the paid denominator

Take g independent arm pairs satisfying (NC1.2), let `C_i=[A_i,B_i]`, and retain the exact positive core

\[
Z_m=E H_T((-I)^m C_1\cdots C_g),\quad T>0.
\]

This is the prior before inserting the core. Write `a_d=tr(M_{1,d}⋯M_{g,d})`. Matrix Fourier multiplication gives the exact absolutely convergent identity

\[
Z_m=\sum_{d\ge1}(-1)^{m(d-1)}d\,e^{-(d^2-1)T/2}a_d.
\]

For SU(2), each a_d is real because it is an expectation of a real character, but it need not be nonnegative. If `R_d=∏_i||M_{i,d}||op`, define

\[
E_T=\sum_{d\ge2,\ d\ even}d^2 e^{-(d^2-1)T/2}R_d,
\quad O_T=\sum_{d\ge3,\ d\ odd}d^2 e^{-(d^2-1)T/2}R_d.
\]

Whenever O_T<1,

\[
\boxed{\left|\frac{Z_0-Z_1}{Z_0+Z_1}\right|
 \le E_T/(1-O_T).}\tag{NC1.5}
\]

The denominator2(1−O_T) is indispensable. Reusing HH3's denominator≥2 would be unjustified for these matrices.

A convenient weaker bound, with `R_d≤ρ^g` for all d≥2 and `A=ρ^g[H_T(I)−1]<1`, is `|b|≤A/(1−A)`. The rational checker uses still weaker `A≤83ρ^g` after proving `H_{1/16}(I)<83`, including the entire representation tail.

For **g=13, s=t=1, T=1/16**, it certifies

\[
|b|\le\frac{83(111/200)^{26}}
               {1-83(111/200)^{26}}<1/40000.\tag{NC1.6}
\]

This is a 26-arm positive reference certificate uniform in arbitrary noncentral heat centers. The improvement is the lawful removal of centrality, not a claim of a four-dimensional physical channel.

## New obstacle and next return

The proof multiplied complete matrix expectations using independence. Actual retained side variables correlate arms and handles. Small marginal or even chronological conditional matrix means may fail to multiply. NC2 tests that exact obstacle before attempting a positive latent-mixture adapter. Original sources, ambient cocycle factors and the actual common denominator are not removed.
