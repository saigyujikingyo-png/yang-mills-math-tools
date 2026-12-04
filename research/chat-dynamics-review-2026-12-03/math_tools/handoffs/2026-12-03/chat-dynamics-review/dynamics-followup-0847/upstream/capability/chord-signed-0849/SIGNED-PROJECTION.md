# COL-13: Signed old-plane projection via reflection, targeting the latest 6.38× denominator bottleneck

2026-12-04. Specific follow-up to [Sewn-source-norm 08:34](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d32e97db19fd68196135501dac088347a0ad95a7/research/sewn-source-norm-2026-12-04/math_tools/handoffs/2026-12-04/sewn-source-norm/README.md) and [signed47 original](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bc4eca8a41cca57acf4e9f939fb79034199f2051/research/mirror-response-2026-12-04/math_tools/handoffs/2026-12-04/signed47/README.md). New measurement contract and sharp projection algebra, no claimed new measured u, no independent replay of upstream production data. Preserve the actual original ordinary vacuum and old information.

## 1. Use the signed inner product, not only two positive costs

Let Π be the true old-plane projection. f=f_star=(P−44P²+256P³)M/256 on the central physical state, h old measurable, H=<f,h>. Q=Q(1,2), α=1/16, d=Q−αh; original g=Q−h/2. In original path Hilbert space let k be the finite-branch conditional mean of d (including permitted reflection/multihit), constructed with true stationary roots and a law preserving Π: Πk=Πd. It need not be old measurable. f is the actual central wave embedded into the path, NOT raw future insertion F or the finite branch mean of F. For real-valued quantities put u=<f,k>, A=||f||², B=||k||². Then
    U=<Πf,Πg>=(α−1/2)H + <f,Πk>.
Since 2Π−I is a self-adjoint unitary,
    <f,Πk>=[u+<f,(2Π−I)k>]/2 ≤ [u+sqrt(AB)]/2.
Take min with sqrt(AB). For complex use real parts. This bound is sharp given only (A,B,u) and an unconstrained projection: on the real span of f,k a Householder reflection can map normalized k to normalized f, with Π=(I+reflection)/2. Zero vectors handled directly. Thus there is no universal stronger envelope from just these three scalars. This is a simple but useful additional signed measurement rather than a new abstract projection theorem.

If a known subspace L≤Π (orthogonal projection, e.g. span(h)), write f_L=Lf,k_L=Lk; exactly
    <f,Πk> ≤ <f_L,k_L> + [<f−f_L,k−k_L> + sqrt((A−||f_L||²)(B−||k_L||²))]/2.
Known old Gram can further reduce the cost with no assumed sign of the residual. Use the full joint Gram and simultaneous intervals, not a point estimate of a noisy ratio. The one-dimensional terms can be computed with H, <h,k>, ||h||². Do not assume their numerical values from other layouts or stale events.

## 2. What the actual reported numbers imply

Read 08:34 residual-report.json: B upper .0023789178878044805 and signed old h contribution upper −.000040022037622198086. Latest independent source upper A_new=.000009656612173017475. Earlier independent denominator A_old=.000005101673429650048. The respective published union risk for the original A,B,H combination is .043 and .053. All remain conditional on their own equilibrium / whole-chain / short-purity working models. Do not reuse the retrospective 3.011e-7 cap as independent. Need another explicitly budgeted working event for u.

For threshold U≤.000020, a sufficient upper for u is
    u≤2(.000020+.000040022037622198086)−sqrt(AB).
Using A_old, sqrt(AB)=.00011016561250921873, u gate=+9.878462735e-6. Thus if one can independently certify the actual central-source u≤9.87e-6, the previously reported independent denominator and new residual cap are already sufficient for the original old-plane gate. If u≤0, the upper U≈1.50608e-5 passes. With A_new, u gate≈−3.1522e-5, so that weaker denominator needs a negative signed cross. This is a quantitative trade-off; it is NOT a passed gate.

The existing reported finite-branch F,D signed fork 77.9614±28.2004 ×10^-6 is NOT the new u: given the parent, both finite-branch means retain unintegrated information, and a negative/positive signed fork can differ from true projected pairing. In particular do not plug that number into the reflection certificate. We have not shown that u has a favorable sign.

## 3. Exactly which new conditional readout to measure

Use the original true stationary parent. Independently of the d branch random numbers and of the unpinned parent, generate a source future conditioned on the full central physical slice; use its original three insertions with the frozen coefficients. Conditional independence of this source future from the root given its central slice ensures the cross product with the d branch has expectation u. In the actual ordinary 288-layer heat circle instead condition the source arm on the full central and antipodal physical walls; let m=E[Σc_i M(X_i)|X0,X144]. Keep k's old-plane and ±6 endpoints fixed as in the residual experiment. Exact conditional source draw given its own complete walls and independent randomness gives u_N=<m,k>_N. Use the legitimate gauge-projected ordinary trace/orbit labels; if using raw temporal-gauge endpoints, first pay the [endpoint alignment](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/10d605d5d9bd70a4d6f67dc31a239bffa662b19e/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/collective-followup-0341/ENDPOINT_ALIGNMENT.md) difference. Mere independent finite MCMC branches sharing a parent are not conditionally independent from that parent given walls. Need exact conditional draws or rigorous error control. A valid but possibly expensive design.

One can equivalently take exact central conditional projection of k as well; then norm ≤B and Π preserved. This does not license using finite-sweep central approximate mean as if exact. If an exact conditional source is unavailable, use a genuine wall-pinned approximate conditional sampler with certified relative density, or a separately paid L² approximation to m; [CONDITIONAL-MEAN-ERROR](CONDITIONAL-MEAN-ERROR.md) addresses the former. No claim of solved global conditional sampling.

## 4. Thermal correction, same source

Using the ordinary normalized physical positive transfer and its true kernels, n=N/2, C_i=P^i M P^(n-i), f_i=P^i M1. The two-wall mean is C_i(x,z)/p_n(x,z), two-wall law p_n² π²/Z_N. Thus
    sqrt(Z_N)||m−f||_N
      ≤ Σ_i |c_i| ||(P^i M−M_(f_i) P^i)(P^(n-i)−Π_vac)||_HS
      ≤ 2||M||∞ Σ_i |c_i| sqrt(S_(N−2i)),
with the exact same physical orbit walls; the difference operator annihilates constants and its operator norm ≤2||M||∞. See original [same-bridge](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1b1687ba1865c6ad342e87192634b3ed10502d40/research/same-bridge-2026-12-04/math_tools/handoffs/2026-12-04/same-bridge/README.md). This is a heat-trace upper, not using the unknown small A_f in a denominator.

For the fixed ±6 segment k, with bounded path function and correctly matched ordinary circle/vacuum conditional integration,
    |u_N−u| ≤ ||m−f||_N ||k||_N + ||f||∞||k||∞(S_(N−12)+S_N).
The second term follows by inserting the bounded 12-step path functional into the transfer kernel (domination by B P^12, hence operator norm ≤B), separating the long-arc constant from its trace tail and normalization. The assumptions are exactly the bounded segment and ordinary transfer matching used by signed47; not for arbitrary paths reading the long outer arc.
Use ||M||∞≤16, Σ|c_i|=301/256, ||d||∞≤8.5, ||f||∞≤301/16. On the inherited short trace work event S_j≤.420^floor(j/8) .898^(j mod8) (j≥8), bound ||m−f||_N≤8.4881e-6, ||k||_N≤sqrt(B+8.5²(S276+S288)). This gives |u_N−u|<4.141e-7 (rounded upwards). A sufficient thermal readout upper for the A_old gate is therefore u_N≤9.45e-6 before adding any new conditional sampling/statistical uncertainty, or more conservatively 9.4e-6. This is conditional on the historical work event and exact source conditional sampling. All actual new errors and joint risk must be charged. No new u data available here.

## 5. Further design rule

Before spending many more independent chains solely on shrinking A, compare the cost of this direct signed cross gate with the existing Cauchy gate. Run a preregistered pilot of independently reconditioned source futures with the same original d branch and geometry; monitor both sign and the real conditional mean approximation error. If u is not small, this route does not pass. Do not change the source or winding layout to produce a favorable sign. The finite gate, even if paid, is not uniform in a, volume or late physical times. No new production samples or Lean replay.

