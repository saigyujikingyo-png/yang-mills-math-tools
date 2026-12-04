# COL-25 — A sparse gauge-invariant reveal cap: exact source-weighted exception control and charged-sector retention

2026-12-04. Use same original ordinary physical Wilson pair S=X+Y, w gauge invariant. This is a rigorous small-precision portion of the original localization experiment; no full clock bound or gap. Classical minorization/erasure comparison and maximal-tree gauge invariance are standard; derive their combination explicitly. No new physical production or Lean.

## 1. A stronger experiment with a mask independent of the source

At standardized observation Y_e=sqrt(t) S_e+G_e, ||S_e||<=2, G_e standard Gaussian in R4. Each channel density relative to standard Gaussian is exp(sqrt(t) S_e·y-t||S_e||²/2), bounded below pointwise by
    q_*(y)=exp(-2t-2sqrt(t)|y|).
This lower is independent of the entire original pair. Let epsilon_t=E_gamma q_*, p_t=1-epsilon_t. Jensen and E|G|<=2 give epsilon_t>=exp(-2t-4sqrt(t)), hence p_t<=2t+4sqrt(t).
Split the genuine Gaussian channel into the common density q_*/epsilon_t and the nonnegative normalized residual, with weights epsilon_t and p_t. To generate the original observations, first independently choose an active edge mask I with Bernoulli p_t, independent of the entire original pair. On inactive edges draw common noise, on active edges draw residual channel using the actual S_e. Therefore the original observation is a Blackwell garbling of the experiment revealing I and the exact S_I. It is not equivalent to it, so only the direction "original posterior variance >= stronger experiment posterior variance" is used. No approximate erasure kernel replaces P.

Since w is gauge invariant, the prediction in the stronger experiment is exactly the conditional expectation of w given I and C_I, the complete gauge orbit of S_I (radii plus based cycle holonomies modulo component conjugation; delete zero-radius edges). This follows from invariance under the full vertex group. Thus on the actual gauge-invariant central Hilbert space
    ||E[w|Z_t]||² <= E_I ||E[w|C_I]||².
All terms on the right refer to the same original pair law. C_I may have strong intercomponent correlations; "independent mask" does not make invariant data independent.

This is a legal auxiliary comparison for the initial deterministic time t, not a stopping rule adapted to the original observation filtration. For the whole observation history until t, add an independent Brownian bridge conditional on Z_t, preserving the same experiment. This yields a coupled comparison with the original path law; it is not a new anisotropic clock with a missing terminal precision.

## 2. Pay the source-weighted exceptional cluster event EXACTLY

For t<=t0=1/4096, p_t<=2/4096+4/64<1/15; maximum vertex degree6, so 5p_t<=1/3. The probability of an active self-avoiding path of length r somewhere on a graph with V spatial vertices is at most
    (6/5) V (5p_t)^r <= (6/5) V 3^-r.
Count at most V*6*5^(r-1) self-avoiding paths, each with independent edge probability p_t^r. A component with graph diameter >=r contains such a path. In particular, for any desired q>0, choose
    r >= ceil[log((6/5)V a^-q)/log 3]
to give failure probability <=a^q. For a polynomial-size physical refinement V=O(a^-p), this is r=O(log(1/a)), physical diameter ar→0. Most of the revealed orbit data in the stronger experiment then consists of microscopic components, but the physical original law on their invariant variables is still coupled.

Crucially, because I is independent of the hidden original pair, the SAME bound holds under every normalized source weight |w(X)|², without a supnorm, entropy, or volume factor beyond the explicit path count. Equivalently the actual contribution from bad masks to any nonnegative conditional source variance is at most Pr(bad) ||w||², since conditional variance<=conditional second moment and I independent. This pays an O(a) exceptional budget for THIS enlarged comparison at fixed t, not PRE-03's whole original stopped path K_w. Do not apply it to an arbitrary event determined by the noisy field rather than the independent mask. For a uniform statement over all spatial sizes use the explicit V dependence; at fixed a, V→infinity can make the global bound trivial.

## 3. Actual charged physical sectors: early localization loss exponentially small

In the ordinary periodic SU(2) spatial transfer, the three center plane flips act on all links crossing a chosen dual plane by -1. They preserve spatial plaquette traces, simultaneous X,Y electric action, Haar measure and the simple Perron vacuum. Thus they commute with P and the ordinary physical pair law is invariant under simultaneous flips. A physical w with character -1 under one such flip tau is automatically centered. This is a real electric-flux sector of the ordinary gauge-invariant Hilbert space, not an arbitrary nongauge auxiliary state.

For a given observed graph I, if every cycle has trivial pairing with tau, there exist vertex signs s_v with s_u s_v=tau_e on its edges (choose signs along spanning trees, consistency on cycles). Composing the original center flip on both full slices with this local gauge transformation leaves every observed S_e unchanged, and sends w to -w. The exact joint law is invariant. Hence E[w|S_I]=0. This also shows E[w|all radii]=0 and, even for arbitrary precision, forest observation cannot predict an odd charged source. Neutral glueball sources need not satisfy this property.

A nontrivial tau cycle on the periodic cubic graph must contain a simple cycle of length at least L, where L is the side in that direction. Count possible such cycles by the same self-avoiding path bound (closing edge probability included); for length k count <=V*6*5^(k-1), so
    Pr(I has a tau-odd cycle) <= (6/5)V (5p_t)^L/(1-5p_t).
With t<=t0 this is <=(9/5)V 3^-L. Since the mask is independent of the source, the stronger prediction has squared norm at most that probability times ||w||². Therefore for all normalized odd charged physical states, at every original finite beta>=t and t<=t0,
    V_w(t)>=1-min(1,(9/5)V 3^-L).
In particular, when the bound epsilon_L<1,
    integral_0^t R_w(s)/V_w(s) ds <= -log(1-epsilon_L).
This directly bounds the true source-aligned physical localization rate for a FIXED nonzero initial precision interval, uniformly over the charged sector, with exponentially small error for fixed physical length L~1/a and polynomial total volume. It does not bound the worst K_w; the remaining interval t0..beta and neutral spectrum are open. The original stage target is not proved.

At fixed finite geometry the gauge-center selection rule also forces the Hermite tensors E[w S^{⊗k}] to vanish for k<L: support of any coordinate monomial of degree k<L has no nontrivial cycle in the chosen direction, and the same compensating sign argument applies. This gives prediction norm²=O(t^L) as t→0 at fixed lattice, with potentially bad geometry-dependent constants. The percolation estimate above is stronger in the stated large-L regime.

## 4. An exact localization of residual covariance support

In the stronger experiment I,S_I, center gauge signs independently constant on each observed connected component preserve all revealed signals. (Include isolated vertices as components.) For any e connecting distinct components, conditional E[S_e|I,S_I]=0, and Cov(w,S_e|I,S_I)=0 for invariant w. Covariance of S_e,S_f for edges between components also vanishes unless they join the same unordered component pair; an internal edge's covariance with an intercomponent edge vanishes. Active edges themselves are fixed. Thus conditional source covariance can remain only on unobserved edges whose endpoints are in the SAME active component, i.e. missing chords that close cycles. This is an exact symmetry statement; if zero observed edges were deleted the stronger residual symmetry only improves. When conditioning further on the generated Gaussian observation, given I,S_I that observation is independent of the hidden pair, so the same identities hold.

Total covariance when forgetting I,S_I gives the original posterior covariance. It also contains covariance of the conditional means across different masks and invariant component data. Neither the above zeros nor the small size of a typical component control that term by themselves. Even a neutral source may be encoded redundantly in the radii of every component. This is the remaining nonperturbative collective issue. Treat these statements as a way to target the actual cycle-closing covariance and correlated component means, not a completed Wilson cap theorem.

## 5. Negative control: gauge symmetry alone does not remove neutral redundancy

Take an abstract gauge-invariant prior on pairs on a large graph (not the Wilson action), with a fair global label A∈{0,1}. Given A choose base X_e=1 and Y_e=q_A with fixed unit quaternions q_A, same at all edges and Re q_0 != Re q_1. Apply independent vertex Haar to both. All S_e have distinct common radii depending on A. The radial observation norms |sqrt(t) S_e+G_e| are independent given A, since conditional on all orientations the radial output laws do not depend on orientation. At any fixed t>0, these norms distinguish A as number of edges grows: e.g. sample average squared norm converges to 4+t r_A² by elementary variance/LLN. The gauge-invariant target w=±1 of the pair label is reconstructed with error tending zero, even though conditional orbit subgaussian, tree orientation Haar and mask estimates all hold. If one wants w to read only X, choose two disjoint gauge orbits for X with different plaquette holonomies and set Y_e=X_e q_A in a fixed representative before the common gauge average; then w(X) is exactly the orbit label and the same radial argument works. This is a countermodel to extending symmetry-only early variance lower to arbitrary neutral states, not a physical Wilson vacuum or a positive-transfer counterexample. It explains why new original-action estimates on correlated invariant component variables are indispensable.
