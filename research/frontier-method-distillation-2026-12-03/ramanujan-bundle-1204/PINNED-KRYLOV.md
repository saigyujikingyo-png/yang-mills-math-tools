# Pinned-wall Christoffel/Krylov certificate for the small denominator — T12

Source target [paired-prefix](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/397d913fa0d49c9376f6b7ad15bddb072e36c2c2/research/paired-prefix-2026-12-04/math_tools/handoffs/2026-12-04/paired-prefix/DATA.md); preceding [BRIDGE-OPERATOR](../fusion-0106/BRIDGE-OPERATOR.md). Standard polynomial variational methods are being combined with the original same-wall physical certificate. This is not a Wilson simulation, not a claim of novelty for Christoffel functions, and not a gap of the physical transfer.

## 1. The actual numerical bottleneck

Paired-prefix fixes F=M(t+2)−cM(t+1), and m=E[F|Y] where Y is BOTH exact antipodal time walls. D=E|m|², not E|F|². The observed D upper endpoints exceed the sufficient fixed-cost thresholds by about 56 and 172 times (4³ and 6³); the direct D point estimate can even be negative from noise. Main frozen C²−DH intervals all cross zero. Six-sweep costs are also too large at the current D upper. Avoid simply increasing outer chains before identifying inner conditional noise. Do not change frozen c or target while comparing the original acceptance gate.

## 2. Polynomial contraction upper bound — no auxiliary gap required

Let Π=E[.|Y] and K be a self-adjoint positive contraction conditional Markov operator preserving the *actual finite-circle conditional law*, pinning the complete two walls. A random scan average of actual single-link heatbath projections is positive; a reversible palindromic product L*L is another choice. ΠK=Π. Even if K pins additional variables, the following upper certificate remains valid (its limit may be too high).

For any real polynomial p with p(1)=1:
    Πp(K)F=ΠF,
    D≤||p(K)F||²=Σ_i,j p_i p_j <F,K^(i+j)F>.
The first equality is exact. On a fixed finite box, if the common fixed space of K equals L²(Y), polynomial minima decrease to D: use powers p(x)=x^m and spectral convergence. For the random scan of *all* unfixed links this fixed-space equality follows from positive density relative to product Haar, intersection of the single-coordinate exterior-measurable spaces, and Fubini. If the sampler is constrained to a smaller support or disconnected fibre, the additional invariants must be checked; no convergence to D follows otherwise.

Scalar form: with moment Hankel matrix B=[<F,K^(i+j)F>]_{0≤i,j≤m}, min over Σ p_i=1 is the Christoffel variational bound for an atom at 1. This includes and extends the two-depth extrapolation used for the old H cost. Apply it directly to the **same cancelled F** on the positive future arm with complete walls pinned, and separately to the trial g preserving its old information for H. No assumption that the two conditional projectors or the auxiliary K's are identical. No use of a physical spectrum in the auxiliary sampler.

## 3. Full matrix version and certified upper Gram

Let F be a row of target functions, A=(ΠF)^*(ΠF). Stack the Krylov rows (F,KF,...,K^mF), with joint Gram G. For fixed matrices C_i with Σ_i C_i=I,
    A ≤ C*G C,   C=(C_0,...,C_m)^T.
If a simultaneous rigorous G^+≥G and G^+>0 is available, let L=[I I ... I] and choose
    C_*=(G^+)^(-1)L* [L(G^+)^(-1)L*]^(-1).
Then the best upper bound in Loewner order supplied by G^+ is
    A ≤ [L(G^+)^(-1)L*]^(-1).
Proof: LC_*=I, write C=C_*+E, LE=0; cross terms vanish because G^+ C_*=L*[L(G^+)^(-1)L*]^(-1). The error is E*G^+E≥0. In the singular case add a positive ridge εI to an already certified PSD upper Gram and use its bound. Never treat an indefinite sample Hankel or a pseudoinverse of noisy Gram as a certified upper bound.

For scalar moments with |M_k−Mhat_k|≤ε_k, a frozen coefficient vector has conservative upper Σ_i,j p_i p_j Mhat_(i+j)+Σ_i,j |p_i p_j|ε_(i+j). For matrix targets use simultaneous Loewner bounds or a valid common matrix norm enclosure. Training can search degree, depth and coefficients (including signed polynomials), but final validation must pay the coefficients, cross terms, and statistical errors. A bound on ||coeff||_1 may prevent noisy high-degree extrapolation. Pointwise wall-measurable coefficients are permitted when K truly pins Y, provided Σ C_i(Y)=I and integrability; freeze the rule and validate it on independent data.

## 4. If an auxiliary conditional gap is independently known

If spectrum of K on Π-perp is contained in [0,1−δ], 0<δ<1, choose
    p_m(x)=Chebyshev_m(2x/(1−δ)−1) / Chebyshev_m((1+δ)/(1−δ)).
Then p_m(1)=1 and
    ||p_m(K)F||²−D ≤4[(1−sqrt δ)/(1+sqrt δ)]^(2m) ||F−ΠF||².
This is an acceleration of conditional integration, not a lower bound on the physical Hamiltonian. The upper certificate of §2 remains true if guessed δ is wrong, but the rate claim does not. Fixed positive heatbath conditional density gives finite-volume ergodicity; no uniform mixing rate is asserted.

## 5. Two-world statistics for a near-zero conditional mean

For a fixed full wall state Y, obtain r≥2 independent conditional futures X_i, scalar real F_i with mean μ and variance σ². For μ² use the cross-replica U statistic
    U_r=[(Σ_i F_i)^2−Σ_i F_i²]/[r(r−1)].
It is exactly unbiased, and
    Var(U_r|Y)=4 μ² σ²/r + 2σ⁴/[r(r−1)].
Expand F_i=μ+e_i; linear and degenerate cross terms orthogonal; only matching unordered pairs contribute to the latter's variance. This variance formula only requires conditional second moments and independent worlds. In near-cancellation regimes μ≈0 the leading noise term can decrease as 1/r², not 1/r. Outer variance Var(μ²) remains, so the total variance is E[conditional variance]+Var(μ²). This motivates a pilot separating outer variability from inner noise before spending more production-chain budget. A wall-dependent r(Y) fixed by independent pilot is legitimate; optional stopping based on the same inner draws is not justified. For matrix targets use the full symmetrized cross Gram; no clipping negative point estimates.

The same U statistic may estimate ||p(K)F||² using independent conditional K trajectories given the same start, with the polynomial combination within each trajectory (p(K)F is the conditional mean at that start). It is then an estimator of a rigorous upper quantity, not of D unless p(K)=Π. With only finite sweeps, keep it as an upper bound if stationarity and ΠK=Π hold. Do not replace complete physical score cost C by the smaller variance of replica averages, as Codex's prior counterexample shows.

## 6. Practical Codex acceptance
- Keep two walls, same source c and frozen g.
- Compare pinned-wall K polynomial upper D on the SAME original F; keep exact source Gram and independent holdout. Use at least baseline p=1, powers K^k, and small-degree data-driven filters.
- Separately minimize old-prediction upper H with a correct pinned-old update, keeping all cross-depth terms. Never impose extra pins unnoticed when claiming convergence to the true old projection.
- Jointly certify |C| lower, D^+ and H^+. Need C_-²>D^+H^+, not two unpaired favorable estimates. If conditional simulations cannot provide a tight D, measure direct target bridge innovation from fusion-0106 as alternative.
- Treat fresh branch sampling and physical thermal-to-vacuum errors separately; no new Wilson data have been produced.
