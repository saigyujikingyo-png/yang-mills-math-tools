# COL-22 — Simultaneous all-link Gaussian-auxiliary innovation with direct physical price

2026-12-04. Builds on COL-21 and the established two-stage auxiliary Gaussian reformulation of Wilson plaquettes, e.g. [Vairinhos–de Forcrand, JHEP 12 (2014) 038](https://doi.org/10.1007/JHEP12(2014)038), arXiv:1409.8442. Our particular real quaternion implementation and the relative conditional-channel comparison below are rederived. No claim of novelty for Hubbard–Stratonovich integration, no proof of uniform collective gap.

## 1. Exact magnetic split on a single spatial slice

For an ordinary oriented positive plaquette write a=u v, b=s t as the two length-two paths between the same vertices, so B_p=Re(a b^-1)=a·b. All four quaternions are distinct unit links. Introduce a real Gaussian Q_p:
    exp(β a·b)=exp(-β) ∫ exp(√β Q·(a+b)) γ(dQ).
Fix Q, r=|Q|, c=√β r, qhat=Q/r (irrelevant arbitrary unit if Q=0), O_Q(v)=qhat conjugate(v). Quaternion multiplication and conjugation are orthogonal for unit factors, and Q·(uv)=r u·O_Q(v). Split each of the two paths independently with R:
    exp(c u·O_Q v)=exp(-c) ∫ exp(√c R·(u+O_Q v)) γ(dR).
Thus each plaquette has two R's and one Q; the prefactor exp(-β-2c) is part of the joint law. For fixed Q,R, the exponent is linear in every original link. Its contribution to the first path's two link fields is √c R and √c O_Q^T R, with O_Q^T R=conjugate(conjugate(qhat) R). The same applies to the second path. This uses SU(2) quaternions; do not assume the same R4 formula for SU(N).

Given original links, sample Q first from N(√β(a+b),I_4), then each path R from N(√c (u+O_Q v),I_4), independently across plaquettes/branches conditional on Q and links. This is an exact disintegration in real arithmetic; the prefactor exp(-2c) cancels the R normalizers, so the stated Q law is the true conditional marginal. Sampling Q independently AFTER fixing R would not be this rule.

For the dual transfer kernel of COL-21 the formula is an exact positive integral
    T_hat(z,z') = exp[-β(n+n_p)] ∫ exp[-2Σ_p c_p] ∏_e Z_4(|h_e|) dγ(Q,R),
where h_e=√β(z_e+z'_e)+ the sum of the above spatial plaquette fields, Z_4(r)=∫_S³ exp(r q_0)dHaar, n_p counts spatial plaquettes. This expresses the entire dual kernel by single-link normalizers plus Gaussian integrals. Those Gaussian integrals still interact; it is NOT a product partition function or a solved contraction.

## 2. A directly priced all-link central update

Work on the actual stationary original temporal-gauge vacuum path, with central x=X0, neighbors u=X_-1, y=X1. Given original path, draw the seam z|x,y~N(√β(x+y),I) of COL-21 and all central spatial magnetic Q,R as above. Freeze the entire original path outside the central slice and these auxiliary fields. Given this enlarged exterior F_aux the central links are mutually independent tilted S³, with fields
    h_e=β u_e+√β z_e+Σ_(spatial p touching e) h_(p,e)(Q,R).
One can draw every new central link independently from its actual vMF law, simultaneously; no spatial conflict coloring required. All original distributions are retained by marginalization. For any central physical source w define the compressed true conditional variance form
    <w,L_aux w> = E Var(w(X0)|F_aux).
The exterior contains the seam z, hence by COL-21
    0≤L_aux≤I-P.
It is a positive self-adjoint Markov-loss form (one exact auxiliary redraw on the original stationary parent), with identity vacuum loss zero. The latent variables transform covariantly under simultaneous spatial gauge actions: Q transports between the diagonal endpoints and R along the first link of its path; the orthogonal transformations preserve their Gaussian laws and scalar factors. Thus restrict to physical invariant functions. No need to gauge-fix all time slices of a periodic circle in using the local conditional rule; for a genuine finite thermal pilot use local temporal gauge across the relevant seams. That pilot does not identify the thermal target with the physical vacuum.

## 3. New quantitative comparison to any original central conflict color

Let I be any conflict-free spatial link set. Let F_I fix original outside I at the central slice, and all other original times. The true conditional law of active x_e given F_I is independent tilted Haar with original h^0_e. T_I denotes its compressed innovation (central-only, both neighbors pinned). Further conditioning L_aux on the inactive original central variables gives
    L_aux ≥ E conditional variance under the color I and all auxiliaries.
Given F_I, the auxiliaries affected by distinct active links have disjoint support, so this is a product of independent single-link observation channels. All other auxiliaries are conditionally irrelevant. It suffices to price the posterior variance of one q on S³ under the arbitrary tilted prior h^0. We prove a uniform β>=1 coefficient, not optimal.

### Gaussian observation lemma (single-link)

For q~ tilted Haar ν_h, observe Y=√α q+G, G standard R4 Gaussian. Let f in L²(ν_h), g(y)=E[f(q)|Y=y]. The true posterior is tilted Haar h+√α y (because |q|=1). From the reviewed COL-12 uniform tilted S³ Poincare, Var_νh F≤14 E|∇_S³ F|², for arbitrary h; a linear tilt has the log-concave two-coordinate projection used there, (π+2)²/2<14. Conditional covariance of q is ≤I/4 (positive series u(r)/r≤1/4 decreasing and u'≤u/r).
By total variance, Gaussian Poincare conditional on q, and tilted sphere Poincare on q↦E_G g(√α q+G),
    Var(g(Y)) ≤ (1+14α) E|∇g(Y)|²
               ≤ (α/4)(1+14α) E Var(f(q)|Y).
The last is differentiation of posterior: ∇g=√α Cov(f,q|Y), with directional covariance Cauchy. Apply first to bounded smooth g or approximation; at fixed α and finite h the posterior smooth and g square integrable, gradient square integrable by the displayed conditional bound. Thus
    E Var(f|Y)≥ c_G(α) Var(f),  c_G(α)=1/[1+(α/4)(1+14α)].
Complex by real/imag. This price is uniform in h. It is an observation of a single tilted prior, not a global product assumption for arbitrary Wilson marginals.

### Actual two-stage observation, without multiplying two polynomial prices

At a released q in I, given F_I:
- z for its future electric seam is Gaussian with mean √β q plus fixed vector.
- The four adjacent spatial Q_p have Gaussian means √β O_p q plus fixed vectors, with O_p orthogonal (other three links fixed). These five observations have combined deterministic Gaussian signal precision α0=5β. The two Q branches and all irrelevant variables can be generated with ancillary noise independent of q.
- Given Q_p, the R for the branch containing q has mean √c_p O'_p q plus a fixed vector, with O'_p orthogonal and c_p=√β |Q_p|. Their conditional independent additional precision is Σ c_p. Other branches are ancillary after fixing Q.

Call the first-stage event G_good all four |Q_p|≤8√β. Their mean norms are ≤2√β. Uniformly in q and F_I, Gaussian radial tail in dimension 4 and union bound give
    Pr(G_good^c|q,F_I)≤δβ=4(1+18β)e^(-18β).
On good event the total extra precision≤32β. Define a truncated experiment that always sees first-stage observations and sees the second informative R's only if good. This experiment is a Blackwell garbling of ONE Gaussian observation of q at total precision 37β. To verify it, view the scalar precision parameter as time in the vector Brownian signal Y_s=s q+B_s. Given final observation at deterministic time 37β, simulate the Brownian bridge (its law given the endpoint is independent of q). Take first five increments of length β (rotate and shift by the fixed orthogonal matrices and means). Given the first-stage outputs Q, the next four durations c_p are fixed and their sum fits the remaining interval on good event. Brownian increments beyond the first stage are independent conditional on q and first-stage observations, with the required precisions. Apply the known Q-dependent orthogonal rotations and simulate ancillary noises. On bad event stop after first stage. This constructs the truncated experiment using only the stronger observation plus independent randomness, so total conditional variance under the truncated experiment is at least c_G(37β) Var(f).

The full experiment only reduces this truncated variance on the bad event, by at most
    E[1_bad Var(f|first stage)] ≤ E[1_bad |f-E f|²] ≤ δβ Var(f).
This is the key source-relative budget: no division by small source variance, no probability bound substituted for innovation without the uniform conditional tail. Therefore the full posterior variance price ≥c_G(37β)-δβ. For β>=1, c_G≥1/(4802 β²), and β² δβ is decreasing. Use e>5/2 to give δβ≤76 (2/5)^18 /β². Exact rational arithmetic verifies
    1/4802 - 76(2/5)^18 >=1/5000.
Thus every real one-link auxiliary observation channel has centered norm squared≤1-1/(5000 β²). Tensorizing on the actual color conditional product, including arbitrary L² functions and all joint ANOVA degrees, and averaging exterior:
    L_aux ≥ (1/(5000 β²)) T_I,   β>=1.                 (A)
There is no spatial volume multiplier. This compares to every original central-only legal conflict color, and therefore to any fixed convex average. It does not compare the entire full-space conditional variance to L_aux without a further collective estimate. The proof uses a hard cap only for the comparison; the exact sampler itself uses the original untruncated Gaussian law. Uniform local price is intentionally conservative; at β=0 independent and at smaller β one can use other estimates, not needed here.

Note also the converse simple direction L_aux≤I-P already pays physical price 1 directly for the new all-link form. The coefficient in (A) is a relation to earlier local evidence, not another factor to multiply when using L_aux itself. A positive one-step full late matrix W_N*L_aux W_N≥κ a G_N would directly give ||P W_N|| loss (I-P²≥I-P), or an improved coarse/late proof using I-P. No such uniform lower is proved.

## 4. Read the actual all-link conditional variance without extra raw-shear Monte Carlo noise

For independent tilted quaternions q_e under F_aux, write m_e=E q_e, C_e their axial/tangential covariance, u_e=u(|h_e|), v_e=1-4u_e/|h_e| with limiting v(0)=0. The latter is the normalized adjoint expectation: character identity χ_fund²=1+χ_adj and r E(1-x²)=3u give v=(4E x²-1)/3. Thus for a plaquette B_p, its conditional mean is the real ordered product of the means (conjugate inverse edges), and its second moment is (1+(∏ v_e) χ_adj(U_axis,p))/4, where the unit axes are ordered with the same orientations. This follows from representation factorization of independent links. At h=0 choose any axis as v and mean zero.

For a real raw shear or any linear combination M=Σ_p s_p B_p, use l_(p,e) the linear quaternion coefficient of B_p after replacing every other edge by its conditional mean. Its first-order ANOVA component at e is l_(p,e)·(q_e-m_e). Distinct ordinary plaquettes at side>=4 share at most one edge. Their higher-order Hoeffding components are therefore orthogonal. Exactly
    Var(M|F_aux)= Σ_e [Σ_p s_p l_(p,e)]^T C_e [Σ_p s_p l_(p,e)]
       + Σ_p s_p² [Var(B_p|F_aux)-Σ_(e∈p) l_(p,e)^T C_e l_(p,e)].
By polarization this gives the full Gram for arbitrary finite tables of plaquette sums. The last bracket is nonnegative, from the degree>=2 sectors of ONE plaquette. Every overlapping first-order cost retained. This exact formula does not apply unchanged to longer loops with multi-edge intersections or to a general propagated W_N. Independent future worlds and proper vacuum matching are still required there.

## 5. Executed finite thermal diagnostic

[aux-pilot.mjs](aux-pilot.mjs), [AUX-PILOT.json](AUX-PILOT.json). Actual original SU(2) periodic Wilson 4³×8, β=2.299188,4,8; two hot/cold start chains each, 48 burn sweeps, 10 retained configurations per chain spaced by 3 sweeps, two time origins. For each readout construct the original three-slice local temporal gauge, draw exact-in-ideal-arithmetic seam and magnetic Gaussian fields, compute the analytic conditional variance above for raw M=Σ(B_xz-B_yz)/√V, and additionally draw all new x simultaneously. Original six-color variance is averaged across spatial direction/parity with exact single-link covariance given the original exterior. 24 individual action-difference/staple checks, max floating error 3.65e-14. These are small diagnostic chains, not rigorous equilibrium, statistical intervals or pre-registered physical acceptance.

|β|mean auxiliary all-link variance|mean six-color central variance|ratio aux/color|aux degree>=2 fraction|
|---:|---:|---:|---:|---:|
|2.299188|.08082325|.05715664|1.41407|.20285|
|4|.02736372|.01715191|1.59537|.20701|
|8|.00689281|.00399138|1.72692|.21646|

Also archive the actual independent redraw half-difference square, old/new centered squares, mean plaquette, chain rows. Raw equal-time source, finite short heat circle, 6 chains, 60 configurations, 120 readouts. No claim of rigorous floating point exactness, physical vacuum, stable beta scaling or late-state positivity. Local vMF moments computed in binary64 with convergent positive series and roundoff safeguards; ideal rejection is exact but this implementation is not an interval certificate. The sampled all-link variance is a different form from the earlier adjacent-pair heterogeneous mask and should not be compared as if same conditional law.

Next: integrate COL-23's exact collective susceptibility split, and read the actual propagated source under these full central updates via independent physical future worlds. The new algebra permits all-link moves and prices them; it does not rule out collective redundancy encoded in the latent field. No Lean or independent analytical audit.
