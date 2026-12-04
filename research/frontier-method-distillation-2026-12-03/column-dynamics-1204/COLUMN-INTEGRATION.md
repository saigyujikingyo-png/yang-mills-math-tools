# COL-06 — Relative boundary forgetting and certified finite transfer contraction for Wilson columns

2026-12-04. This pays an actual conditional-law approximation, uniform in external Wilson fields, using the one-dimensional product representation in [COL-04](COLOR-TUBE.md). It is not an approximation of the entire four-dimensional Gibbs law or a global MCMC mixing result. The logarithmic contraction is a direct positive-kernel proof of the classical projective-metric/Birkhoff mechanism; see e.g. Birkhoff, 1957, https://doi.org/10.1090/S0002-9947-1957-0087058-6. No worldwide novelty claim. Motivation from OpenAI O(3) relative reference-box transport, Laughlin relative-form perturbation, and prior [positive polynomial cutoff](../ramanujan-mc-0214/POSITIVE-TENSOR.md).

## 1. Boundary forgetting in a MULTIPLICATIVE metric

Fix the actual exterior of a spatial conflict color over a time tube in the ordinary finite-space vacuum temporal-gauge representation. Each column is a one-dimensional chain on S³ with positive nearest-neighbor kernel k(x,y)=exp(β x·y) and arbitrary fixed external fields exp(h_t·x), |h_t|≤4β. Let θ=tanh β. All estimates below hold for every such field sequence and any endpoint values; they do not require an external-field mixing hypothesis.

First, if probability densities p,q have likelihood ratio R=p/q with endpoints m,M, E_q R=1, M/m≤exp(4β), then
    TV(p,q) = E_q[(R−1)_+] ≤ (M−1)(1−m)/(M−m) ≤tanh β.
The first bound uses the secant of the convex positive-part function (with m≤1≤M); maximizing over m at fixed M/m gives (sqrt(M/m)−1)/(sqrt(M/m)+1). Degenerate case p=q gives zero. TV is sup over events (half the L1 density distance).
For any positive base measure r(dy), the normalized kernels p_x(dy)∝k(x,y)r(dy) have log ratio oscillation≤4β for x,x'∈S³. Hence this TV coefficient holds uniformly over arbitrary messages.

For positive continuous functions f,g, define the log ratio oscillation
    d(f,g)=osc log(f/g).
Let K f(x)=∫ k(x,y) f(y)dσ(y). Interpolate f_t=g exp(t log(f/g)), 0≤t≤1. The derivative of log K f_t(x) is the expectation of log(f/g) in the tilted p_{x,t}. Therefore for any x,x',
    |[log(Kf/Kg)(x)−log(Kf/Kg)(x')]| ≤θ d(f,g).
Taking osc gives
    d(K f,K g)≤θ d(f,g).                              (R1)
Multiplying f,g by the same external field or scalar leaves d unchanged. This is the relative/logarithmic version of the one-arm contraction, proven without a probability approximation or spectral gap. Positive functions on compact S³ suffice for all finite messages; limits follow by the uniform estimates.

Consider a truncated time window [−r,r], r≥2, with arbitrary fixed endpoints at ±r and the same actual exterior fields. The left first message is k(endpoint,x), whose ratio oscillation for any two endpoint values is ≤4β. Propagating through r−1 additional K steps and same fields gives left central message ratio osc≤4β θ^(r−1). The right message gives the same. Central marginal unnormalized weight is local field times left and right messages. Thus for two arbitrary endpoint choices, their normalized central marginals μ,ν satisfy the pointwise RELATIVE comparison
    exp(−η_r) ≤ dμ/dν ≤ exp(η_r),
    η_r=8β θ^(r−1).                                  (R2)
Proof: their log unnormalized ratio osc≤η_r; normalization centers the ratio into an interval containing zero. At β=0, central marginal is Haar and η_r=0. This is stronger than merely TV≤2θ^r and is crucial for a nearly canceled target.

For any longer tube containing [−r,r], the central conditional law is a mixture over the true endpoints at ±r, and each component obeys (R2) relative to one frozen arbitrary endpoint pair. The same comparison holds for the mixture, without needing to estimate its endpoint distribution. Let r→∞ at fixed β to get a unique central marginal from the infinite external field history, independent of endpoint choice. For a finite set of times/active links, the same argument with left/right messages gives consistent marginal limits; thus no tail ambiguity for the active 1D column conditional laws. This proves the limit used in COL-04. It is not a uniqueness result for the original four-dimensional Gibbs state.

## 2. All same-color links and true target Gram: relative error, no minimum denominator

If M independent columns are released, their true conditional central distribution is product. Their short-window approximations, with arbitrary fixed endpoints per column (may depend measurably on fixed exterior), have joint density ratio between exp(−Mη_r) and exp(Mη_r). For chosen ε>0, β>0, sufficient
    r≥ 1 + ceil[ (2/cβ) max(0,log(8βM/ε)) ], r≥2,
    cβ=sech²β,
since θ^(r−1)≤exp[−cβ(r−1)/2]. For any β(a)≤c0 log(1/a)+O(1), c0<1/2, and M polynomial in a^-1, ε fixed or inverse polynomial, ar→0. This is a vanishing physical temporal support for the *conditional column integration*, not a claim about physical correlation length.

For an arbitrary square-integrable target w of the central variables (other variables fixed by exterior), whenever exp(−ε) μ≤hatμ≤exp(ε) μ:
    exp(−ε) Var_μ w ≤ Var_hatμ w ≤exp(ε) Var_μ w.
Proof: Var is infimum of ∫|w−c|² over constants c; compare every c before taking infimum. This applies to any linear combination of a target table W, so the entire conditional covariance Gram is compared in Loewner order without inversion, without a sup-norm bound and without absolute error divided by tiny source norm. After integrating the same original exterior distribution, the same bound holds for the expected conditional innovation T_I,R. If using independent pair readout (1/2)E|w(x)−w(x')|², pointwise product comparison pays at most exp(±2ε), while the infimum argument is sharper. These statements compare the SAME function w on the same conditional central space. Approximating w itself (e.g. finite-circle two-wall mean vs true vacuum) still has its own relative error. The outer exterior distribution is NOT replaced by an approximate one.

This directly addresses the current third-shear small denominator: the approximation error of the column conditional release is *relative in every target direction*, independent of how weak the third time combination is. It does not provide the missing positive target response or solve the sampling noise of estimating it.

## 3. Deterministic positive polynomial evaluation of each 1D central marginal

To avoid uncontrolled finite-sweep conditional updates, take the short window with arbitrary endpoints and approximate each positive local factor by a shifted Taylor polynomial. Bond factor exp[β(1+x·y)] has argument in [0,2β]. Field factor exp[4β+h_t·x] has argument in [0,8β], since |h_t|≤4β. Shifts are constant and cancel in normalized conditional probabilities. For degree K,
    E_K(u)=Σ_(j=0)^K u^j/j!,   0≤u≤8β,
    (1−δ) exp(u)≤ E_K(u)≤exp(u),   δ≤e^(8β) 2^(-(K+1)).
Use the exact Poisson tail bound from RMC-02. A rational safe choice is δ≤2^(2 ceil(8β)−K−1), since e<4. All polynomials are positive on the actual domains.

For [−r,r], N_f=4r−1 factors (2r temporal bonds, 2r−1 active on-site fields). Normalized full-window density ratio is between (1−δ)^N_f and (1−δ)^(-N_f), and marginalization preserves it. For M independent columns choose δ≤min(1/2, ε/(2 M N_f)); then −M N_f log(1−δ)≤ε. Add the boundary budget ε from §2, or split an overall desired error into two halves. Total relative covariance comparison exp(±2ε) for the same target (not its approximation), uniformly in actual external fields.

The central marginal of one approximate chain can be computed by exact transfer of polynomials:
- Let B_K(x,y)=E_K(β(1+x·y)), F_t(x)=E_K(4β+h_t·x).
- Start left message with B_K(endpoint,x). For each new time integrate m_{t-1}(p) F_{t-1}(p) B_K(p,x) over p. Output polynomial in x of degree ≤K. Similarly right message.
- Central unnormalized marginal is left × field × right, degree ≤3K. Integrate for its normalization, using original probability Haar on S³.
- Exact Haar moments: odd coordinate exponent gives zero; for all even 2r_i, ∫Π q_i^(2r_i) dσ = Π (2r_i−1)!!/[2^R(R+1)!], R=Σ r_i. They are rational.
The messages use at most binomial(K+4,4) monomials, so the number of polynomial coefficient arithmetic operations per time step is polynomial in K; exact rational coefficient sizes, conditioning of arithmetic, evaluation and sampling complexity require separate implementation. For rational exterior quaternions and β, coefficients are rational. For actual real input, use certified intervals/approximation of fields and a further log density error budget; do not treat approximate floats as exact original law. No claim that the entire 4D tensor network or the outer source expectation is computationally cheap. The one-column contraction is genuinely 1D and fixed local dimension.

This provides an implementable deterministic approximation to each independent central color variable. One may sample the positive 3-sphere polynomial density via certified sequential angular/coordinate conditional integrations or another rigorous local sampling method. This note provides the density/normalizer and relative error contract, not an implemented certified continuous sampler. For an arbitrary bounded observable the central product distribution can be sampled columnwise; for actual W=P^n v, must still recompute its true conditional future using legitimate independent arms and pay its own variance/cost.

## 4. Acceptance experiment for third-shear-gate

- Start from the fixed original geometry and frozen third-time coefficients in [third-shear-gate](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ff9443786f0309aa00754264dd4137344aff6eeb/research/third-shear-gate-2026-12-04/math_tools/handoffs/2026-12-04/third-shear-gate/README.md): four-grid (13,−842,4096)/4096, six-grid (17,−659,4096)/4096. Keep the full three-column target/Gram as well as these frozen directions.
- For one legal color tube around the central wall, condition on actual exterior, including remote wall and necessary seam. With time gauge chosen and justified for this finite circle, the active links form independent 1D chains. Compare direct finite-column transfer marginals, short truncated marginals with arbitrary endpoints and polynomial densities; verify bounds on a small fixture. Do not falsely identify two-wall thermal target with true one-wall vacuum.
- Use two independent completions of the whole color at the wall; for each completion use independent future worlds conditioned on its own full walls. Estimate full covariance of target differences. Actual target conditional error and outer sampling coverage are separate from the uniform relative column integration budget.
- If positive, compare same source to true-vacuum physical COL-04/COL-05 with original heat-to-vacuum and phase bounds. If not, test intercolor redundancy or use physical coarse blocks, not merely more bare loops.
No new actual Wilson chains, no continuous sampler or 4D contraction implemented in this turn; no Lean. The new proved component is exact relative boundary/truncation control of the original conditional column law. Remaining collective spatial response/coverage is open.

## 5. Conservative numerical scale (not a production observation)

At β=2.299188, cβ≈0.0394738; with M=64 and ε=0.01, the conservative uniform arbitrary-boundary replacement radius from §2 is about 593 lattice steps. This exceeds the available half-circumference of the current 288-layer heat circles. Do not claim those samples already permit such a truncation. In the small-box pilot use the actual specified finite tube endpoints (no boundary replacement needed), and test exact polynomial transfer / relative polynomial tail. The asymptotic ar→0 statement is conditional on the running relation and is not an assertion that this conservative bound is already small at production β. 
