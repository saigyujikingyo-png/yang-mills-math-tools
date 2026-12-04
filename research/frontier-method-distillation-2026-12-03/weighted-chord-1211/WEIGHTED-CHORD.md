# COL-15 — Directional weighted chord estimate: arbitrary-field adjacent pair at O(beta^-1)

2026-12-04. Chat-side continuation after the user reports Codex quota exhausted. Strengthens the independently reviewed [COL-12](../chord-signed-0849/CHORD-PAIR.md); see [Codex post-cutoff](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/72a2d180eae5bd6bed1696e869f3694b406b08c6/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/dynamics-followup-0847/POST_CUTOFF.md). This is an actual local original Wilson conditional inequality and its physical comparison, NOT uniform collective coercivity or a mass-gap proof. No global novelty assertion.

## 1. A directional chord lemma

On the open unit disk D in R² take an arbitrary normalized log-concave density p, extended by zero. Fix a unit direction e and write u(z)=1+e·z, G(z)=I-zzᵀ. For independent X,Y~p write z=(1-t)X+tY, d=Y-X, τ=t(1-t), and A0=1-|X|², B0=1-|Y|², C0=|d|². Then
    1-|z|²=(1-t)A0+tB0+τ C0,
    2z·d=A0-B0+(2t-1)C0.
The Sherman-Morrison identity and weighted Cauchy give
    dᵀ G(z)^(-1)d
       = C0+(z·d)²/(1-|z|²)
       ≤ A0/[4(1-t)] + B0/(4t) + C0/(4τ).
Indeed the Cauchy bound on the squared numerator is the sum A0/(1-t)+B0/t+(2t-1)² C0/τ; adding C0 gives the displayed expression. At boundary/degenerate points use interior limits. For p with a density these exceptional points have measure zero.
The last upper is at most 1/τ: t A0+(1-t)B0+C0=1+(1-t)|X|²+t|Y|²-2X·Y≤4.
It is ALSO at most u(z)/τ². In fact A0≤2u(X), B0≤2u(Y),
    C0≤(|X+e|+|Y+e|)²≤2(√u(X)+√u(Y))²≤2u(z)/τ,
and t A0+(1-t)B0≤2u(z)/τ. Taking the geometric mean of the two upper bounds,
    dᵀ G(z)^(-1)d ≤ √u(z)/τ^(3/2).                   (1)

COL-12's exact independent chord density comparison, rederive by log-concavity and Hölder with y=(z-(1-t)x)/t:
    p_t(z)≤p(z) t^(-2t)(1-t)^(-2(1-t)) ≤p(z)(1+2√τ)^2.
For a smooth scalar g, |d·∇g|²≤(dᵀG^-1 d)∇gᵀG∇g. Apply Cauchy along the chord with positive weight
    w(t)=τ^(-3/4)(1+2√τ).
Integrate with independent X,Y and use (1) and p_t≤p(1+2√τ)^2. The time coefficient after division by w is exactly w. Thus
    Var_p g≤(I0²/2) E_p[√u(z) ∇gᵀG(z)∇g],
    I0=∫_0^1 w(t)dt=B(1/4,1/4)+2B(3/4,3/4).        (2)
Here B is the beta function. Both endpoint singularities are integrable. For an elementary constant, split at 1/2 to obtain
    ∫τ^-3/4≤8√2, ∫τ^-1/4≤8/(3√2),
    I0≤(32/3)√2.
Smooth interior functions with finite energy follow by applying the path integral and Tonelli to interior chords; this suffices for the circle average of a smooth sphere function. Real/imaginary splitting covers complex functions.

## 2. Lift and match the conditional covariance weight

For the true pair on S³×S³, density proportional to exp(β x·y+A·x+B·y), β>0, put r(y)=|A+β y|. Choose the two-dimensional projection plane containing A and B, e=A/|A| in this plane (arbitrary if A=0). As in COL-12, the y marginal has log-concave disk density because log Z_4(√s) is increasing concave in s≥0, with Z_4 the unit S³ exponential integral. The conditional residual angle is uniform on a circle. The metric inverse base block is G(z)=I-zzᵀ, angular inverse is (1-|z|²)^-1. Write s=|A|/β≥0. Then
    (r/β)²=(s-1)²+2s u(z) ≥ u(z)/2.
For u≤1 minimize over s≥0 at s=1-u to obtain 2u-u²≥u; for u≥1 the minimum is at s=0 and equals 1≥u/2.
Use (2) for the circle average and Jensen for its base gradient. It costs C0=I0²/√2 in the weighted sphere energy (r/β)|∇f|². For the angle, ordinary circle Poincare costs at most 4 in the same energy, because 1-|z|²≤2u≤4r/β. Hence for the actual y marginal ν,
    Var_ν(g) ≤ C E_ν[(r(y)/β)|∇_S³ g|²],
    C=max(4,I0²/√2)≤1024√2/9<161.                  (3)
No field magnitude factor. The analytic beta integral constant is much smaller than 161; we use the elementary rational-safe bound. The weight can vanish only at an isolated point when s=1; it is not replaced by a strictly positive minimum.

## 3. Local channel price with optimal large-beta exponent

For any f in L² of x marginal, g(y)=E[f(X)|Y=y], the true conditional law is tilted S³ with field A+βy. The conditional covariance of X is bounded by I/r for r>0 (also I/4 everywhere), using u_4'(r)≤u_4(r)/r≤1/r, where u_4=Z_4'/Z_4. The ratios follow from the positive Bessel series as in COL-09/12. Directional covariance Cauchy gives
    |∇g|² ≤ (β²/r) Var(f|Y=y).
For complex f use real/imag. At fixed finite parameters g is smooth by differentiation under the positive compact kernel. At r=0 use the finite I/4 bound and note the weight in (3) is zero.
Thus
    Var(f) = E Var(f|Y)+Var(g) ≤ (1+161β) E Var(f|Y).
The true centered conditional channel has maximal correlation squared ≤1-c_lin with
    c_lin(β)=1/(1+161β).
At β=0 the pair is independent and c=1. A better analytic constant can use (3). At finite production beta the previous COL-12 coefficient is often larger; take the maximum of all proved prices, including strong-field 5/9 under its own exterior condition. No assertion of optimal numerical constant.
The large-beta exponent is optimal in a universal arbitrary-field bound: A=B=0 has uniform marginals, and the fundamental coordinate is an eigenfunction with conditional coefficient u_4(β). Its posterior relative variance is 1-u_4²≤4/β for β≥2 by u_4≥1-2/β (COL-09). Thus no universal c with slower decay than O(1/β) is possible for all fields. This is a local pair statement, not a physical spectrum claim.

## 4. Physical and computational consequence

As in COL-04/05/09/12 and the reviewed 09:14 innovation protocol, freeze the actual complete two-slice exterior of a spatial conflict color in the original ordinary finite-space Perron vacuum. Genuine pairs are independent. Tensorization gives D2=I-P²≥c_lin T_pair for arbitrary L² central physical functions. More precisely use the heterogeneous product mask with c_e=max(c_lin,c_chord,sech²β,valid strong-field price). On each conditional ANOVA sector S its cumulative price is 1-∏(1-c_e). This lowers the asymptotic joint degree for order-one all-bad price to O(beta), and the uniform-pair innovation sufficiency scale from a beta² to a beta. It does NOT show that actual late states have that innovation or those degrees. The central-only release has price 1 but a different innovation; do not equate them. The log-concave disk structure was proved for an adjacent pair with linear external fields, not arbitrary long-column messages.

In the actual low band E≤E0, <w,T_pair w>≤(1-e^-2aE0)/c_lin ||w||². To obtain a mass lower one still needs the matching opposite lower on all necessary actual nonvacuum low/late states. No global spatial mixing assumed, no continuum/phase coverage, no new production chain or Lean proof. Use the weighted chord proof for independent mathematical review.

## 5. Certified rational improvement of the constant: 83 in place of 161

The original elementary bound C<161 is valid. A sharper finite rational certificate reduces it to C<83, without any floating-point special-function assertion. For α=1/4 or 3/4, let
    J_α=Σ_(k=0)^20 [(1-α)_k/k!] 2^-k/(k+α) + 2^-20/(21+α).
By the binomial series, symmetry and 0<(1-α)_k/k!≤1,
    B(α,α)=2∫_0^(1/2) t^(α-1)(1-t)^(α-1)dt ≤ 2·2^-α J_α.
Use rational upper endpoints 2^-1/4<840897/1000000, 2^-3/4<594604/1000000, 1/√2<707107/1000000 (verify by fourth/square powers). The script check.mjs computes
    I_bound=2*(840897/10^6)*J_(1/4)+4*(594604/10^6)*J_(3/4),
and verifies I_bound≤10.806 and (707107/10^6) I_bound²≤83 exactly in rational arithmetic. The decimal display of the latter bound is 82.55577347035. Thus all statements with 161 in the elementary proof can be strengthened to
    c_lin(β)=1/(1+83β).
The analytic constant (3) is unchanged. This is an explicit improvement in the sufficient lower, not a claim that 83 is optimal. [CHECKS.json](CHECKS.json) contains the actually executed checks. The first attempted tighter integral decimal check used too coarse root endpoints and failed; the rational endpoints above were then refined and the complete suite passed.
