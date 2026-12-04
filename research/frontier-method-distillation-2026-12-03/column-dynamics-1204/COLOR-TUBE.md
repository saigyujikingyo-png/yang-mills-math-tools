# COL-04 — Whole-color temporal column comparison (no interaction-degree cost)

2026-12-04. Direct finite ordinary Wilson vacuum theorem, building on [COL-01](../collective-dynamics-0315/ONE-ARM.md), [COL-02/03](../collective-dynamics-0315/README.md), and Codex [Sol bridge kernel](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cbce755870741202810346065bad93207ac4e287/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/sol-exploration-0217/sol_crossdomain_bounds/REVIEW.md). The key new combination is conditional temporal-column factorization plus maximal correlation contraction and tensorization. Tensorization itself is classical [Witsenhausen, SIAM J. Applied Math. 1975](https://doi.org/10.1137/0128010). No worldwide priority claim, no uniform physical mass-gap assertion.

## 1. Work on the actual ordinary vacuum representative

At fixed finite spatial periodic box with sides >=4, use the temporal-gauge positive transfer T=M K M on the product of SU(2) spatial links, with M=exp(β S_sp/2), K(x,y)=exp(β Σ_e x_e·y_e), probability Haar; q_e∈S³ unit quaternion, β>=0. Its unique positive Perron vector is gauge invariant and the restriction is the original physical transfer on gauge-invariant functions. This is precisely the construction in COL-01; see [Creutz, temporal gauge transfer](https://doi.org/10.1103/PhysRevD.15.1128). Use the stationary two-sided Markov path of this representative. Physical pairings on gauge-invariant central functions w are the actual ordinary Wilson vacuum pairings. The auxiliary non-invariant sector is not declared physical. Conditional releases below are in this representative, not automatically the same as updates of original ungauge-fixed link variables with temporal links pinned. A physical identification/phase transfer beyond this finite vacuum must still be paid.

Let I be any independent set of spatial links in the conflict graph whose edges join links sharing a spatial plaquette. It can be one whole color, χ≤13 (max degree≤12), independent of spatial volume. In the time tube -R<t<R, R≥2 integer, release all x_{e,t} for e∈I and fix the full exterior F_I,R, including endpoints at t=±R and every other spatial link at all times. The exact finite conditional density of the released variables is a product over e∈I of one-dimensional chains
    dμ_e ∝ exp[β Σ_(t=-R)^(R-1) q_t·q_(t+1) + Σ_(t=-R+1)^(R-1) h_{e,t}·q_t] Π_t dHaar(q_t),
with q_±R fixed and ||h_{e,t}||≤4β. Every spatial plaquette reads at most one released link; for each fixed neighbor the plaquette trace is linear in that quaternion, including inverse orientation. The temporal action couples only the same spatial link in adjacent slices. The Perron boundary factors cancel in this finite interior conditional law. This remains valid for arbitrary actual exterior, with no high-temperature assumption, for every finite β.

Set Jw=w(X0) on path space; define the compressed color-tube innovation
    T_I,R=J*(I−E[.|F_I,R])J,   0≤T_I,R≤I.
This is generally not a projection on central space. It need not be equal to a marginal vacuum color heatbath or the old-face fibre projection.

## 2. A one-arm contraction for an arbitrary positive chain message

For any conditional one-dimensional transition, after integrating its remaining future,
    p_t(dy|x) ∝ exp(β x·y) r_t(dy),
where r_t is a positive finite measure independent of x. It contains arbitrary frozen field and endpoint information. Log likelihood ratio for x,x' oscillates by at most 2β||x−x'||≤4β. COL-01's Hellinger/secant argument therefore gives, for ANY input law μ of x, with ν=μp:
    Var(E[f(X)|Y]) ≤ (1−sech²β) Var_μ f.
Brief proof: conditional pair kernel κ(x,x')=∫ (dp_x/dν)(dp_x'/dν)dν≥(∫sqrt(dp_x dp_x'))²≥sech²β; expected posterior variance is 1/2∫|f(x)−f(x')|² κ μ(dx)μ(dx'). Consequently the centered conditional expectation from X to Y has L² norm ≤θ=tanh β. The bound is independent of μ and the future message. For a time-inhomogeneous chain, its successive conditional expectation maps take centered functions to centered functions under the actual marginal at each step; Markov composition multiplies the norms. Over s time steps maximal correlation ≤θ^s.

For independent pairs (X_e,Y_e), with possibly different marginal laws, the tensor product conditional expectation has centered norm max_e of the single-pair centered norms. Proof: L² product decomposes orthogonally into tensor products of constants/centered spaces; on a sector S of nonempty active coordinates the norm is at most the product of their norms ≤max, while all-constant space has norm one. This holds on all L² by density, not only additive or bounded-degree functions. Apply it conditional on the fixed exterior of the real Wilson tube.

## 3. Physical theorem

For any integer 1≤s<R,
    <w,(I−P^(2s))w>=E Var(w(X0)|X_s)
                     ≥E Var(w(X0)|X_s,F_I,R)
                     ≥(1−θ^(2s)) <w,T_I,R w>.
The first equality is original reversible Markov stationarity; the second is monotonicity of conditional variance. Conditional on F_I,R, w can be an arbitrary function of all active central variables (others fixed). The active pairs from 0 to s are independent columns, and their maximal correlations are ≤θ^s, so the final variance estimate follows from tensorization.

Thus on the physical gauge-invariant space:
    I−P^(2s) ≥ (1−tanh^(2s) β) T_I,R.                  (C1)

This is a whole-color comparison: no factor equal to number of active links, no polynomial degree restriction, no bound on full intercolor correlations, no maximum Gram inverse, no need for an auxiliary mixing theorem. It is an actual inequality of the original physical transfer at every finite β. Gauge stability of the fixed link set under simultaneous gauge transformations means the compressed form respects the physical restriction. The inequality holds for complex combinations by polarization.

At s=1: D2≥cβ T_I,R for *any* R≥2, cβ=sech²β. For b≥2, operator monotonicity of k_(b/2)(t)=(b/2)t/[1+(b/2−1)t], scalar 1−x^b≥k_(b/2)(1−x²), and concavity relative to zero give
    I−P^b ≥ k_(b/2)(cβ T_I,R) ≥ k_(b/2)(cβ) T_I,R.
The latter uses T_I,R≤I. At fixed physical h=ba and actual β(a)≤c0 log(1/a)+O(1), c0<1/2, coefficient tends to one. Do not assume this asymptotic relation for the actual selected Wilson trajectory without checking it.

For any probability weights p_c over a conflict coloring, let T_col,R=Σ p_c T_{I_c,R}. Because C1 holds for every color, D2≥cβ T_col,R, and
    I−P^b ≥ k_(b/2)(cβ T_col,R).                     (C2)
Retain this stronger operator form, not just the scalar factor times T_col,R. If actual nonvacuum T_col,R≥γ_a I, it suffices that b cβ γ_a stays bounded below by positive constant. A fixed γ_a is more than necessary. More generally a common nonzero spectral fraction above O(1/(b cβ)) suffices. Do not replace the nonlinear compression by a false Jensen lower bound on the target first moment. The same holds for any finite group of released independent links, not arbitrary overlapping blocks.

## 4. Entire temporal histories and vanishing physical buffer

For fixed β, F_I,R decreases as R grows. The central conditional law of the active color converges to a product determined by the other-color path alone; see [COLUMN-INTEGRATION](COLUMN-INTEGRATION.md) for explicit uniform boundary forgetting and proof. In a finite spatial box, for each e the central marginal is determined by the infinite sequence of external fields via a boundary-independent limit; uniqueness of this one-dimensional conditional law follows from TV contraction, not from four-dimensional uniqueness. Consequently for bounded central w, E Var(w|F_I,R)→E Var(w|F_I,∞) where F_I,∞ fixes only all other color histories. Extend to L² by contraction/density (at fixed finite β/box). C1 at fixed s survives R→∞. No assumption that a general decreasing sigma-field intersection equals F_I,∞ without this argument.

For 0<a<1, if β≤c0 log(1/a)+O(1), c0<1/2, then θ^r≤exp(−cβ r/2) for β>0. A logarithmically enlarged microscopic time buffer r∼e^(2β) log(M/ε) suffices to forget arbitrary boundary for M active links (explicit constants in companion note). At polynomial M=O(a^-p), this buffer has physical width ar→0. Thus the color histories can be integrated with a vanishing physical time-width computational window at this assumed running rate, even though spatially many links are updated. This is an actual scale advantage, not a proof of infrared mass.

## 5. Identify precisely the remaining collective obstruction

Let U_R be the sigma-field of all links outside the full finite time tube (no spatial colors pinned), and Q_c=E[.|F_Ic,R] act on path space, Q_*=E[.|U_R]. They obey Q_c Q_*=Q_* and preserve the original path law. For finite spatial box and finite tube, positive joint density on product Haar inside tube implies intersection of ranges of all Q_c equals range Q_* (conditional Fubini / equivalence to product reference on each tube exterior). Thus a zero color innovation for all colors means measurability with respect to U_R. But a quantitative approximate tensorization constant for these colors is a new spatial mixing/coercivity input, not supplied by temporal column contraction. High β may have strong intercolor collective correlations.

A concrete way of testing without full gap of a global Gibbs sampler: define positive self-adjoint path operator K_R=Σ p_c Q_c. Then
    T_col,R=J*(I−K_R)J.
For m≥1, scalar 1−t^m≤m(1−t) gives
    D2 ≥ (cβ/m) J*(I−K_R^m)J.
Thus if after m legitimate randomized whole-color tube refreshes the correlation of the same central source decreases, the corresponding original physical loss has a certified lower. An actual bound
    ||Jw||²−<Jw,K_R^m Jw>≥η||w||²
uniform over relevant physical w and m=O(b cβ) would pay a common physical coarse loss using C2 applied to the compressed positive T'=J*(I−K_R^m)J. More exactly D_b≥k_(b/2)(cβ/m T')≥k_(b/2)(cβ/m) T'. No assumption that compressed power equals power of compression. A polynomial number of tube refreshes with arbitrary growth is not enough; compare to b cβ or use stronger short-tube polynomial price in COL-05. No auxiliary sampler is called the physical transfer.

A direct conditional variance measurement:
- Freeze actual target m_c from third-shear or W=P^n v in true vacuum; keep all three columns and actual mother Gram.
- Given the same true exterior, independently resample the whole central color from its exact column marginal, independently per link but preserving temporal external messages. Recompute actual target on each completed full central state (or the original pair of time walls in finite circle). Use independent future-arm reads to get squared difference of conditional means. No replacing physical full-score cost by replica variance.
- In thermal circle, choose tube avoiding remote wall, retain that wall in F; exact color factorization holds locally after a legitimate gauge representation/boundary handling. The finite circle variance of the two-wall mean is not D2 of the true vacuum. Pay separate same-target root-norm transfer and conditional sampling changes, as TUBE-THERMAL / Codex Sol review.
- Try finite scan K_R^m or the whole-color direct variance before spending more resources adding a fourth bare loop trial to a nearly blind table. The new third-shear frozen weak direction is the specific first test.

## 6. Counterexamples

Even a perfect (θ=0) product-channel contraction within each released color cannot control a target that is already almost completely reconstructible from the other colors. Abstract two-spin law with X_1=X_2 with probability 1−ε (positive probability on all four states), w=X_1 or normalized sum: whole single-coordinate innovations tend zero while total variance stays one. In Wilson, no assertion that such collective redundancy is absent at physical cutoff; excluding it is the remaining spatial issue. Similarly a shared slow mode with physical eigenvalue 1−a² is compatible with all necessary inequalities if all color innovations vanish adequately. Do not infer masslessness from one unsuccessful experiment.

No new Wilson production chains, no Lean replay. All estimates are derived for actual ordinary finite vacuum conditional Wilson law; scale uniform collective input and continuum/phase/full spectrum remain open.
