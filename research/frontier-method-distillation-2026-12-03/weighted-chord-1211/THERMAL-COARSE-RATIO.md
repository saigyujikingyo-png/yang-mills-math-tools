# COL-17 — Positive two-arc thermal ratio: an independent coarse physical-loss check

2026-12-04. Combines the exact positive thermal polynomial expansion in [sewn-source-norm](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d32e97db19fd68196135501dac088347a0ad95a7/research/sewn-source-norm-2026-12-04/math_tools/handoffs/2026-12-04/sewn-source-norm/MATH.md) with [Codex 09:14 backward Gram](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/72a2d180eae5bd6bed1696e869f3694b406b08c6/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/dynamics-followup-0847/sol_lowband/REVIEW.md). This is a practical alternate direct measurement of the original physical loss (and a diagnostic for insufficient L coverage). It does not derive a positive Wilson loss from local action, nor establish a physical seed. Basic trace positivity and log-convexity are standard. No novelty claim.

## 1. One positive insertion with variable outer time

In the ordinary fixed finite-space physical vacuum use P=e^(-aH), 0≤P≤I, simple normalized top Ω, trace class sufficiently large powers. Choose bounded gauge-invariant multiplication operators M_i and finite real or complex polynomials p_i(z)=Σ_(j=0)^d c_ij z^j padded to common d. Let
    O_i=Σ_j c_ij P^j M_i P^(d-j),   W_i=O_i Ω=p_i(P) M_i Ω.
Center at the actual vacuum if needed. For the raw odd shear M vacuum mean is zero. All source filters, normalizations, geometry and P fixed across time lengths. For s,m≥0 with adequate trace convergence define
    F_(s,m;ij)=Tr(P^s O_i* P^m O_j).
This is a PSD matrix, the unnormalized ordinary thermal insertion Gram at circumference s+m+2d, using a finite signed combination of original correlations:
    F_(s,m;ij)=Σ_(u,v) conj(c_iu)c_jv Tr(P^(s+2d-u-v) M_i* P^(m+u+v) M_j).
Let λ_r be transfer eigenvalues with r=0 vacuum. For any source coefficient z,
    z*F_(s,m)z=Σ_r λ_r^s ||P^(m/2) O_z e_r||².
Hence (in Loewner order)
    F_(s,m)=G(m)+R_(s,m), G(m)=W*P^m W,
    R_(s,m)≥0,  R_(s+t,m)≤q^t R_(s,m),
where q<1 is a verified upper on the fixed-box physical nonvacuum transfer endpoint (e.g. S_l=Tr' P^l≤q^l from an appropriate finite-box heat-tail event, or q=S_l^(1/l)<1 if S_l<1). It is a fixed-cutoff input, not assumed to be uniform physical gap. No mixing condition beyond the exact physical trace identity. In particular all the inserted operators O_i stay fixed when only s changes.

Exact vacuum extraction:
    [F_(s+t,m)-q^t F_(s,m)]/(1-q^t) ≤ G(m) ≤ F_(s+t,m).      (4)
No bound on ||M_i||∞ divided by the tiny source norm is required; the error is measured by the same positive thermal insertion on the shorter arc. Another equivalent interval:
    0≤F_(s+t,m)-G(m)≤ q^t [F_(s,m)-F_(s+t,m)]/(1-q^t).
This is a relative-to-observed insertion contamination check, not ordinary trace-tail suppression alone. Sharp for a single excited outer eigenvalue q. If data intervals make the lower indefinite, no lower in those directions. Cannot use different polynomials, cutoffs, actions, phases, or arbitrary two unrelated thermal circles. Need the same P and exact arc lengths.

## 2. Normalize actual measurements safely

Finite normalized Wilson thermal expectations give Y_(s,m)=F_(s,m)/Tr P^(s+m+2d), NOT F directly. Suppose a simultaneous Loewner interval Y^-≤Y≤Y^+ and 1≤Z≤1+S^+ is valid. Since true Y≥0,
    Y^-≤F≤(1+S^+)Y^+.
Even if Y^- is indefinite, its lower role is valid. Keep the actual two lengths' trace bounds, same bare beta/spatial volume and sign coefficients. The finite-sample matrix may be indefinite; do not clip its eigenvalues as if a certified lower. The right normalization is physical ordinary gauge-projected trace, not ungauged temporal-gauge full trace. A positive lower thermal trace budget cannot be freely transferred to raw endpoint kernels.

For the original f_star take d=3,c=(0,1/256,-44/256,1), same source M. The six grouped cross coefficients in (1) are precisely the same signed moments as in sewn-source-norm, but now the outer arc s is changed, keeping m fixed. Actual relative contamination may be much smaller than an absolute heat-tail times bare supnorm; this is a new two-length contract, not a reported new data result.

## 3. Coarse physical loss check without resolving an O(a) difference

Let G_j=W*P^(2j)W. At chosen late depth N and coarse interval b≥1, aim to certify
    G_(N+b)≤r G_N,  0<r<1.                                (5)
For example using (4), a sufficient **entire matrix** working condition is
    F^+_(s+t,2N+2b) ≤ r [F^-_(s+t,2N)-q^t F^+_(s,2N)]/(1-q^t).
All intervals must be jointly valid. This uses three insertion tables (s,m), (s+t,m), (s+t,m+2b), i.e. appropriately longer time circles. No need to simulate nested independent future worlds or invert the target Gram to measure the *actual* physical coarse loss. It may still be difficult because the signed source and late norms can be tiny; ordinary long-time signal-to-noise not automatically solved. More measurements can also bound G_(N+b) from below to diagnose lack of physical loss.

For each fixed z, log m_j=log ||P^j Wz||² is convex. Its secant slope on [N,N+b]≤log(r)/b. For s0≤N, j≥0 with s0+j≤N+b, the endpoints of [s0,s0+j] are at most the endpoints of [N,N+b], and the convex secant monotonicity gives
    G_(s0+j) ≤ r^(j/b) G_s0.
Zero denominators treated by spectral positivity; for j=0 equality. For real j one can use continuous spectral powers with the same convexity. Thus the source low-energy weight obeys
    μ_(a,z)([0,E])/||Wz||² ≤ e^(2a E (N+b)) r^((N+b)/b).
On a matched physical refining trajectory with a b→h>0, a N→∞ and r uniformly below one, this would exclude normalized limit source spectrum below -log(r)/(2h). The statement needs the same normalized source spectral matching/Portmanteau and full coverage as the earlier Codex theorem. It does not assert these conditions have been paid.

This coarse ratio need not resolve a tiny O(a) microscopic difference. It is complementary to A_N≥κ a G_N: if (5) passes but the one-step heterogeneous L innovation gate fails, the measured L/approximation may be too weak even though the source exhibits actual physical contraction over this finite window. If neither passes, neither is evidence of gaplessness. An unbounded sequence or same-state continuum argument still needed. Unlike L comparison this direct spectral measurement by itself does not explain why the contraction is uniform from original dynamics.

## 4. Optional positive one-step loss extraction

For m≥0 define D_(s,m)=F_(s,m)-F_(s,m+2). It has PSD expansion with O_i* P^m(I-P²) O_j inside the trace, and true vacuum contribution W*P^m(I-P²)W. The same two-outer-length formula (4) applies, with separately normalized thermal insertions. This enables a direct upper/lower of physical D2 on the same late source and comparison with the measured L. Differences of measured noisy matrices are not automatically PSD lower endpoints. Prefer the coarse loss (5) where resolving a microscopic O(a) difference is the limiting cost.

No new Wilson time-circle data were generated in this turn; this is an independently derived diagnostic and proposed preregistration. Need actual finite and continuum source data, correct statistical events/thermal normalization, no hidden spectral assumption. 
