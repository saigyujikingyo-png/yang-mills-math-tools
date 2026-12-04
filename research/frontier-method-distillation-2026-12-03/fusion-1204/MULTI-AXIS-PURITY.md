# Four-axis purity bootstrap (Q4) — mathematical derivation and Wilson interface

2026-12-04 UTC. Generalization of the public OpenAI Haldane bootstrap, not a claim of novelty relative to all literature and not a proof of Wilson mass gap. Main source: [Haldane bootstrap.tex](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/build/bootstrap.tex). Existing YM interfaces: [short-circle](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/930c434a1ea313c1067c5296d7ee076a83f9df9b/methods/short-circle.md), [thermal-limit](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/930c434a1ea313c1067c5296d7ee076a83f9df9b/methods/thermal-limit.md), [flux](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/930c434a1ea313c1067c5296d7ee076a83f9df9b/methods/flux.md).

## 1. Statement surface

Fix cutoff a and a single bare action. Let Z(n)>0 on rectangular periodic lattices of lengths n=(n_0,...,n_{d-1}), even integers at least 4. Assume for each direction i and each fixed transverse tuple, Z(n)=Σ_j λ_j(n_hat_i)^{n_i}, with λ_j≥0 (or absolute values of real eigenvalues for even n_i), finite moments and the same Z for all directions. Each list includes multiplicities. Different directions have different operators. No assumption of clustering or a mass gap.

D_i doubles coordinate i; D_S doubles all in S. Define Q_i(n)=Z(D_i n)/Z(n)^2 in (0,1]. Let u be a simultaneous bound on **all first cube edges**:

    1-Q_i(D_S n) ≤ u,  S⊆{0,...,d-1}\{i}.

This is d*2^(d-1) inequalities. In an isotropic theory at a cubic starting n=(N,...,N), permutation symmetry means only d distinct inequalities, corresponding to |S|=0,...,d-1. Thus one path of d ratios, from N^d through (2N)^d, suffices. Without the symmetry, one path suffices only if its weighted product Z(2n)/Z(n)^(2^d)≥1-u, since this product is invariant under path reordering and each factor ≤1. The product of path-edge purities has exponents 2^(d-k) at step k=1,...,d. Do not infer every edge from merely one good outgoing edge.

## 2. Cube propagation proof

Define f(t)=t²/[2(1-t)²]. For fixed transverse tuple, squaring and renormalizing the eigenweights proves

    1-Q_i(D_i n) ≤ f(1-Q_i(n)).

For completeness: write weights w_j≥0, Σw_j=1. Purity Q=Σw_j². Then 1-Σw_j⁴/Q²=2Σ_{j<k}w_j²w_k²/Q² ≤(1-Q)²/(2Q²). The elementary cancellation identity for i≠j is

    Q_i(D_j n)=Q_i(n)^2 Q_j(D_i n)/Q_j(n)^2.

Let k∈{0,1,2}^d encode n(k)=2^k n coordinatewise. Induct on r=# twos in k, restricting target i to k_i=0. Let a_0=u. If all such edges with at most r−1 twos have defect ≤a_(r-1), choose a j with k_j=2. The cross identity at k−e_j gives

    Q_i(k) ≥ Q_i(k−e_j)^2 Q_j(k−e_j+e_i).

The first factor has r−1 twos and i at 0. The second is an own-axis doubling of Q_j(k−2e_j+e_i), whose j coordinate is 0 and which has r−1 twos. By induction and own squaring its defect is ≤f(a_(r-1)). Therefore if a_(r-1) is small enough that f(a_(r-1))≤1,

    1-Q_i(k) ≤ 1-(1-a_(r-1))²(1-f(a_(r-1)))
             = 2a_(r-1)−a_(r-1)²/2 ≤2a_(r-1).

Take a_r=2^r u. At each edge of the next cube based at 2n, the direction coordinate i is 1 and all other exponents are 1 or 2. It is an own-axis doubling of an edge with i at 0 and at most d−1 twos. Hence every new-cube defect is bounded by f(2^(d-1)u).

For d=4 and 0<u≤1/64, all intermediate quantities ≤1/8; consequently

    f(8u)=32u²/(1−8u)² ≤ (2048/49)u² <42u².

Set C=42, r=42u<1, u_j=r^(2^j)/42. Inductively every first edge at base n_j=2^j n has defect ≤u_j. This is quadratic propagation in size, not a fixed loss per scale. In the u=0 case all defects remain 0.

## 3. Interpolation and full finite-volume physical gap

Take direction 0 as time; t_j=2^j n_0. Let even spatial sizes L_i lie between n_{i,j} and 2n_{i,j}, i=1,2,3 (bounded aspect ratios with common scale; not arbitrary independent growth). For one positive power-sum Z(t), moment monotonicity gives Z(q)≤Z(p)^(q/p) for q≥p. Apply in each spatial direction, with other lengths fixed, at times t_j and 2t_j respectively. With V=Π_i L_i/n_{i,j}∈[1,8],

    Z(L,t_j) ≤ Z(n_j)^V,
    Z(L,2t_j) ≥ Z(2n_j)^(V/8).

Thus temporal purity Q_0(L,t_j)≥ [Z(2n_j)/Z(n_j)^16]^(V/8) ≥ Z(2n_j)/Z(n_j)^16 ≥ (1−u_j)^15 ≥1−15u_j. The path product identity proves the middle inequality and the last bound uses Bernoulli.

Largest physical Gibbs weight ≥purity >1/2, so the top transfer eigenvalue is simple. If λ_1>0 is the next eigenvalue, the gap in physical units is Δ_a(L)=−a^(-1)log(λ_1/λ_0). Its ratio obeys

    exp(−a t_j Δ_a(L)) ≤ 15u_j/(1−15u_j)
                       ≤ [15/(42(1−15/64))] r^(2^j)
                       < r^(2^j).

Therefore

    Δ_a(L) > log(1/(42u))/(a n_0).

For λ_1=0 the positive-spectrum complement is empty and the bound is automatic. The u=0 case has only one positive eigenvalue. The theorem controls all physical eigenvectors in the trace, not only the selected shear source. Increasing the time length at fixed spatial sizes cannot decrease thermal purity (via normalized eigenweights, or log-convex power sums). The argument covers all larger even cubic spatial sizes if the initial spatial lengths are equal.

## 4. Applicability to the unmodified finite Wilson action

For SU(2), Z_beta(n)=∫Π_edges dHaar(U_e) exp(β Σ_p ReTr(U_p)/2) with all Haar measures probability. Choose any axis i. On one transverse slice, set M(U)=exp((β/2)Σ_spatial p B_p(U)), B_p=ReTr U_p/2. Let K be convolution with product of single-link kernels k(U_l U_l'^{-1})=exp(β ReTr(U_l U_l'^{-1})/2). Positive character coefficients: expand exp((β/2)χ_fund) as a positive sum of tensor powers, whose irreducible multiplicities are nonnegative. Thus K is positive compact (continuous kernel on compact product group); M is bounded positive for each finite β, slice. Gauge projection Π is Haar averaging over slice gauge transformations, commutes with K and M. T=Π M K M Π on gauge-invariant slice Hilbert space is positive compact. Trace of powers n_i≥4 equals the original Wilson integral by cyclic composition of kernels, inserting Π as independent temporal-link variables and combining half-spatial weights. No temporal-link gauge fixing or factor of gauge group volume is needed. The kernel is Hilbert–Schmidt, so powers ≥2 trace class. This is the standard positive physical Wilson transfer construction (Lüscher 1977; Osterwalder–Seiler 1978), specialized to the present normalization.

All four directions use exactly the same action and scalar Z; constant factors exp(c*volume) would cancel in Q, but arbitrary direction-dependent normalization does not. Center projection or twisted seam may change the representation when axes rotate; the above proof is for ordinary full gauge-invariant periodic trace, **not** a proof of neutral-sector multi-axis moment identities. If that stronger seed is too hard because of flux sectors, the neutral route must build a common multi-axis positive projected partition separately. Do not substitute improved non-reflection-positive actions.

## 5. The genuinely missing physical seed, and how to read it

At each lattice cutoff a on the actual Wilson trajectory β(a), choose even N(a) with aN(a)→ℓ>0. Freeze the same action and five nested isotropic rectangular geometries n^(k)=(2N repeated k times, N repeated 4−k times), k=0,...,4. The required four simultaneous inequalities are

    Z(n^(k+1))/Z(n^(k))² ≥ 63/64,  k=0,1,2,3.

If proved uniformly for small a, the Q4 argument yields a full finite-volume mass bound with liminf ≥ log(64/42)/ℓ, plus vacuum purity tending to one in large physical boxes. If transferred through the specified continuum and large-volume limit with the existing thermal-limit / separated word assumptions, this gives a gap in the reconstructed nontrivial physical theory. That continuum transfer must be checked independently (field/domain matching, selected phase, limiting word density). No such four uniform seeds are known from the current archive. Fixed β finite-box or one-axis high purity does not pay them. Not a claim that these seeds are necessarily easier than the original problem; the point is to give a finite set of common physical-scale inequalities with an exact unbounded-scale closure.

## 6. Positive ratio experiment: swap-seam / common baseline

For each Q_i, take two independent copies of periodic n box. Reconnect their two closing seams in direction i so as to form one periodic D_i n box. Keep all link variables as a bijection of product Haar spaces. Let Δ=Σ_changed B_p(new)−Σ_changed B_p(old). Only the two cross-seam sets (3*transverse volume each in 4D) change; |Δ|≤12 V_transverse. Exactly

    Q_i(n) = E_{old⊗old} exp(βΔ).
    log Q_i(n) = ∫_0^1 β E_s Δ ds,

where the tilted law is proportional to the old product density times exp(s βΔ). This interpolates by a positive weight, not by a physical transfer claimed positive at every s. d/ds E_s Δ=β Var_s Δ≥0. Thus monotone Riemann lower/upper sums of certified simultaneous expectation bounds enclose log Q_i. Alternative beta-thermodynamic integration also possible. Reweighting has potentially severe overlap/area cost; need true bridge overlap or rigorous conditional integral variance, no assumption of equilibrated MCMC. Integrating the expectation bound along a mesh requires control across all s. Using exact ratio cancels extensive free energy; error must resolve −log(63/64)≈0.01575. Existing thermal-blocks, short-circle and seam tools should be examined for this seed.

## 7. Negative controls and scope

- Z(n)=2^{n_0} satisfies every axis power-sum assumption, Q_0=1, while Q_i=2^{−n_0} for i≠0. A single-axis purity is not a cube seed.
- Symmetric independent-line toy Z(n)=Π_i(1+r^{n_i})^{Π_{j≠i}n_j}, 0<r<1, has a positive power-sum in every axis. Doubling another coordinate squares Q_i, so the staggered seed can be far worse than base outgoing purity.
- Positive ordinary trace includes all flux sectors. Failure of the seed doesn't show the neutral local gap is zero.
- This new interface is algebraic/conditional, not an independent verification of Wilson weak-bare-coupling physics. The original Haldane proof's results are not needed as an accepted theorem: the relevant probability and cancellation identities have been rederived above. Literature priority not settled.
