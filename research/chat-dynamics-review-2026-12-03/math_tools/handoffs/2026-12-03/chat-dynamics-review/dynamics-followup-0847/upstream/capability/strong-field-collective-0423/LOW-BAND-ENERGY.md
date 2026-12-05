# COL-10 — Low-energy weighted plaquette smallness, not just vacuum typicality

2026-12-04 UTC. Direct original finite-space ordinary Wilson transfer estimate, for all actual low-band states. Motivation: COL-09 strong-field exceptional columns and Codex source-weighted rare-event bridge. This is a useful new nonperturbative **necessary** bound; it does not provide the missing conditional variance lower or a mass theorem. No assumed global gap, uniqueness of infinite-volume phase, or perturbative running rate. Need independent mathematical review. Uses the same actual gauge-invariant restriction of the positive Perron temporal-gauge representative as COL-01; do not transfer to a different selected phase without proof.

## 1. Normalize the electric factor before estimating the vacuum eigenvalue

At finite periodic spatial box (ordinary sides >=4), let n=3 spatial volume be number of spatial links, also number of spatial plaquettes. Set
    U_sp(x)=Σ_(spatial p)(1−B_p(x)),
    U_el(x,y)=Σ_e(1−x_e·y_e),
    z_β=∫ exp[-β(1−q_0)]dσ(q),
    K_β(x,y)=z_β^(-n) exp[-β U_el(x,y)],
    M_β(x)=exp[-β U_sp(x)/2],
    T'=M_β K_β M_β.
This is the original unprojected positive Wilson transfer multiplied by one common scalar. K_β is positive self-adjoint Markov convolution in probability product Haar, hence norm ≤1. M_β≤1. The simple positive Perron vector ψ is gauge invariant and the original physical P is restriction of the ground-state transform with P=T'/λ0 in the unitarily equivalent Haar representation. Write λ0 top T' and ||ψ||_2=1. For β≥1 we show
    e^(-L0 n)≤λ0≤1,       L0=5/2+log 128.
This is uniform in β, unlike a direct unnormalized Haar cap estimate.

For a unit S³ cap of geodesic radius δ≤1, its Haar probability is ≥δ³/16: (2/π)∫_0^δ sin² θ dθ≥8δ³/(3π³)>δ³/16. Choose δ=1/(2√β). If every spatial link lies in this cap around identity, then each plaquette distance to identity ≤4δ and 1−B≤8δ². Thus U_sp≤2n/β. If both x,y lie in the product cap, U_el≤n/(2β). Further
    z_β=(2/π)∫_0^2 e^-βs sqrt[s(2−s)]ds ≤ sqrt(2/π) β^-3/2 ≤ β^-3/2.
Let f be normalized indicator of the full cap. Its squared Haar probability normalization is p≥(β^-3/2/128)^n. The Rayleigh quotient is ≥p z_β^-n e^(-5n/2) ≥e^(-L0 n). No gauge projection loss needed: top of full transfer is already physical gauge invariant by strictly positive Perron uniqueness. Test indicator need not itself be gauge invariant. The β^-3/2 factors cancel, crucially.

## 2. Spatial action bound for every normalized low-band state

Let π=ψ² dx, w physical, ||w||_π=1, in actual energy band 0≤H≤E, P=e^-aH. Use f=ψw in Haar representation. T' inverse on this band has norm ≤λ0^-1 e^(aE). The exact relation
    M_β^-1 T'=K_β M_β
has operator norm ≤1. Therefore
    E_π[|w|² exp(β U_sp)] = ||M_β^-1 f||²
                            ≤ λ0^-2 exp(2aE)
                            ≤ exp(2 L0 n+2aE).
Jensen under the probability |w|²π yields
    S_w := E_π[|w|² U_sp/n] ≤ (2L0+2aE/n)/β.
It also gives a global tail under the state-weighted law:
    Pr_w(β U_sp/n ≥ u) ≤ exp[-(u−2L0)n+2aE].
No supnorm of w required. In particular even the source-weighted average bare spatial plaquette deficit is O(1/β). If w=P f0 with ||w||=1, replace aE in this spatial estimate by log||f0||, which is a same-source consecutive norm ratio for a propagated wave. No transfer of this estimate to an arbitrary different thermal two-wall target.

## 3. Electric action bound in the actual low-energy weighted path

Let ρ(dx,dy)=λ0^-1 ψ(x)M(x)K_β(x,y)M(y)ψ(y) dxdy be the actual ordinary Perron pair law. Set s=E_ρ |w(X)||w(Y)|; by self-adjoint Markov positivity,
    1≥s≥<w,Pw>≥e^-aE.
With t=β/2, the kernel e^(t U_el) K_β has constant row/column integral (z_(β/2)/z_β)^n, hence this is an upper bound on its L² Haar operator norm by Schur (no pointwise comparison with an arbitrary w). Since ||M ψ |w|||_2≤1, 
    E_ρ[ e^(β U_el/2) |w(X)||w(Y)| ] ≤ λ0^-1 (z_(β/2)/z_β)^n.
Using cap radius 1/√β and the previous upper integral,
    z_β≥ e^-1/2 β^-3/2/16,
    z_(β/2)/z_β≤16 e^(1/2) 2^(3/2)=:Cz.
Jensen under the probability s^-1 |w(X)||w(Y)|ρ bounds its electric mean by 2(L0+log Cz+aE/n)/β. Transfer to the desired probability |w(X)|²ρ using
    E_ρ ||w(X)|²−|w(X)||w(Y)|| ≤ ||w(X)||_2 ||w(X)−w(Y)||_2
          ≤ D:=sqrt[2(1−e^-aE)].
Since 0≤U_el/n≤2,
    E_w := E_ρ[|w(X)|² U_el/n]
       ≤ 2(L0+log Cz+aE/n)/β +2D.
This also works at the preceding pair with weight |w(Y)|² by reversibility. For moving the state weight between adjacent time slices,
    E ||w(X)|²−|w(Y)|²|≤2D.
Thus normalized bounded observables (range [0,2]) change their weighted expectations by ≤4D per time step. No assumption that w itself is pointwise positive.

## 4. Weighted density of exceptional pair columns

At t=0,1 in temporal gauge, external fields A_e=β(spatial staples at 0+X_-1,e) and B_e similarly at 1 with X_2. For bad e (one norm <4β), either A·x/β<4 or B·y/β<4. Each dot is sum of five actual corresponding plaquette half traces. Hence pointwise (sum over ALL spatial links, not a fixed color)
    #bad/n ≤ [4U_sp(X0)+4U_sp(X1)+U_el(X_-1,X0)+U_el(X1,X2)]/n.
A spatial plaquette touches exactly four spatial links; each electric defect at one seam is counted once. This uses the exterior-defined good criterion of COL-09, not conditioning on selected link values. Averaging with |w(X0)|² on the same stationary true path,
    E_w[#bad/n]≤8 S_w+2 E_w^electric+20 D,
where use S_w bound in §2 and E_w^electric bound in §3. This is O(β^-1+sqrt(aE)+aE/(β n)), uniformly in spatial size. For a translation-invariant normalized physical state, the weighted probability of bad at any fixed link of a given orientation is at most three times this average by spatial translations. It does not require w to have a bounded polynomial degree. For arbitrary w, only average over links asserted.

## 5. Exact remaining difficulty

This is more than ordinary vacuum high-probability smoothness: it constrains all normalized actual low-energy states and hence partially rules out their concentrating on configurations with a positive density of bad staples. However a small density of defects can still carry all of a state's variation; configurations can share collective coarse data despite small local defect density. The bound is not on the conditional variance fraction lost by discarding bad columns. It does not prove T_good≥κ a on low-band nonvacuum, nor uniform collective coercivity. In particular absolute errors of order 1/β are much larger than a, so cannot subtract them from an O(a) innovation target for free.

Together COL-08/09/10 suggests target-specific multiscale conditional ANOVA or gauge-coarse coordinates rather than demanding fast local scans. Precise near-zero target: on the actual low band prove a lower <w,T_good w>≥κ a (or a heterogeneous weighted innovation of same scale) for normalized vacuum-orthogonal w. Existing D2≥5/9 T_good would then exclude energies below 5κ/18 asymptotically. This is the missing nonperturbative physical inequality, not delivered. A route through a rare defect support would need a relative estimate on its source-weighted conditional variance, not just its average occupancy.

All statements at finite ordinary Wilson vacuum, no new proof of infinite volume / continuum field existence or matching. The actual analytic inequalities are derived above; independent mathematical audit and complete physical source/phase limits remain. 
