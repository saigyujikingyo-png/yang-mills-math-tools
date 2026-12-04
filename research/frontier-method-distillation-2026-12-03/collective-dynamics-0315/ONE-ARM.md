# COL-01 — One-arm Wilson channel: a useful physical-cutoff exponent

2026-12-04. Independent continuation of Codex [sol-exploration-0217, bridge kernel](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cbce755870741202810346065bad93207ac4e287/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/sol-exploration-0217/sol_crossdomain_bounds/REVIEW.md), our [DYN-03](../dynamics-perimeter-bernstein-1204/COMMON-TRUNK.md), and standard positive Wilson transfer ([Lüscher 1977](https://doi.org/10.1007/BF01614090), [Osterwalder–Seiler 1978](https://doi.org/10.1016/0003-4916(78)90039-8)). Actual finite ordinary Wilson vacuum comparison; no physical mass gap, no general DLR/phase claim, no worldwide novelty claim.

## 1. Exact physical channel in a finite spatial box

Let M(x)=exp(β S_sp(x)/2), S_sp the sum of all spatial plaquette half-traces on a slice. Use probability Haar on spatial links q_e∈S³ and unprojected temporal-gauge transfer T=M K M, K(x,y)=exp(βΣ_e x_e·y_e). This is positive (tensor-character expansion), compact, strictly positive kernel. It commutes with simultaneous spatial gauge action, so its simple positive Perron vector ψ is gauge invariant. The usual gauge-projected physical transfer agrees with the restriction of T to gauge-invariant functions; inserting the gauge average on each time link yields the Wilson physical trace, and original temporal-gauge physical insertions agree in the ordinary time vacuum. All statements below can first be proved for the full auxiliary temporal-gauge Markov representative and then compressed to physical gauge-invariant functions. It is not a claim that the ungauged spectrum is the physical spectrum.

Normalize ||ψ||=1, Tψ=λ0 ψ. Define φ=Mψ, Z(x)=∫K(x,y)φ(y)dy. Then
    ψ=M Z/λ0,  π=ψ² dx,
    P_x(dy)=K(x,y)φ(y)dy/Z(x),
    ρ(dx,dy)=π(dx)P_x(dy)=λ0^-1 φ(x)φ(y)K(x,y)dxdy.
The ground-state transformed P is positive self-adjoint Markov, 0≤P≤I. For gauge-invariant f its physical action is the original one; P=e^(-aH) on the physical Hilbert space. In finite heat circles or a different phase do not assume this ψ, or one-wall stationarity; transfer the same physical source separately.

## 2. Use just ONE time arm instead of both

On the true two-slice law,
    <w,(I−P²)w>=E Var(w(X)|Y).
This is exact by reversibility: E[w(X)|Y]=Pw(Y). For any measurable central label G=G(X) (may include all old faces, all other links, or a more general fibre), conditioning on G only reduces expected variance:
    I−P² ≥ L_G := I−Q*Q,  Qw=E[w(X)|G,Y].
Here operators act on the full central space before physical compression. No temporal score assumptions or independent two-arm sampling are needed. On G=g write μ_g=Law(X|G), ν_g=Law(Y|G), q_x=dP_x/dν_g (positive finite-volume kernel gives common density versions). Then
    <w,L_G w> = (1/2) E_G ∫∫ |w(x)−w(x')|² κ_g(x,x') μ_g(dx)μ_g(dx'),
    κ_g(x,x')=∫ q_x q_x' dν_g.
The same identity holds for finite complex target tables, with outer product of differences.

For d(x,x')=Σ_e ||x_e−x'_e||_R4, the exact ONE-arm likelihood log ratio is
    log(p_x(y)/p_x'(y))=βΣ_e (x_e−x'_e)·y_e −log[Z(x)/Z(x')].
Its oscillation in y is at most 2β d(x,x'), even though φ has all interactions. If two probability densities have log-ratio oscillation at most 2D, the affinity satisfies A≥sech(D/2): the ratio R has mean 1, endpoints m,M, and √R lies above its secant giving (1+√mM)/(√m+√M)≥sech((log M/m)/4). By Cauchy on ν_g, κ≥A². Therefore
    κ_g(x,x')≥sech²(β d(x,x')/2).
No physical gap and no global Gibbs mixing used. Contrast Codex's two-arm likelihood which pays twice the temporal exponent. Rare bin/localized likelihood comparisons also apply directly to this ONE arm, with original conditional ν_g and source pair law. Do not replace ν_g by a global or uniform label law.

## 3. A sharp uniform marginal single-link comparison

If G retains all central links except e, then d≤2 on each fibre. More generally any measurable central partition whose fibres have l1 chord diameter ≤D0 gives the analogous statement:
    I−P² ≥ c (I−Π_G),  c=sech²(β D0/2).
For one edge e, c=sech² β. The projection I−Π_G is the true **marginal vacuum slice** conditional innovation, not the three-slice Wilson local heatbath. Its conditional law generally contains the unknown vacuum boundary factor. A gauge-stable choice of G makes Π_G preserve physical invariance; otherwise use the full auxiliary comparison and compress only at the final physical pairing.

Sharpness over channels with this oscillation: symmetric binary x,y∈{±1} with P_x(y)∝e^(βxy) gives λ=tanh β, D2=sech² β on centered X, and Π_G constants for a single active coordinate. Thus this universal likelihood estimate cannot be improved by arbitrary positive-channel algebra alone. It is not a Wilson counterexample.

For real r≥1 and x∈[0,1], x^(−r)≥1+r(x^(-1)−1) (when x>0; endpoints by continuity), hence
    1−x^r≥ k_r(1−x),  k_r(t)=rt/[1+(r−1)t].
k_r is operator monotone on positive operators. Put r=b/2 for integer b≥2; using D2=I−P²,
    D_b=I−P^b ≥ k_(b/2)(D2) ≥ k_(b/2)(c)(I−Π_G).
For single edge and actual refining b≈h/a, if β(a)≤c0 log(1/a)+O(1) with c0<1/2, then b sech² β→∞, and this coefficient tends to 1. More generally require b c→∞, no specific running law presumed. In conventional pure SU(2) perturbative asymptotic scaling β=4/g0²~[11/(3π²)]log(1/(aΛ)), coefficient 0.3715<1/2. References [Nauenberg–Schalk–Brower](https://doi.org/10.1103/PhysRevD.24.548) (b0=11/(24π²)) and [asymptotic scaling relation](https://arxiv.org/abs/hep-lat/0512038). The chosen mathematical Wilson trajectory must independently satisfy the upper rate; perturbative scaling is NOT a proof of actual physical scale matching or mass gap.

For any physical low-band w∈1_[0,E*](H)H:
    ||(I−Π_G) w||² ≤ (1−exp(−2aE*))/c ||w||².
For single-link G this is O(a exp(2β) E*) and vanishes at the stated logarithmic rate. Duality bounds the entire range of the marginal conditional projection (not just a polynomial or single loop):
    ||E_low (I−Π_G)||² ≤ min(1,(1−exp(−2aE*))/c).
In particular all marginal one-link conditional residuals, even an infinite ill-conditioned function dictionary in that residual space, lose normalized low-band overlap. This is an exact stronger necessary condition on genuine soft states, with no small Gram inverse or bound on polynomial degree.

Variable fibre diameter: if D_G is a G-measurable upper diameter, c(G)=sech²(βD_G/2), then D2≥c(G)(I−Π_G). Multiplication by c(G) commutes with Π_G, and the coarse bound is k_(b/2)(c(G))(I−Π_G). This is useful for adaptively selecting a partition by actual old information; it must be a true central label with the given fibre property, not a pair-dependent conditioning chosen after seeing the pair. With arbitrary source pair weight j, use L_G≥(1/2) E[κ_lower Δw*Δw] and spectral amplification without claiming the form is a projection.

## 4. Collective gap: precisely what is still missing

The estimates hold for every local e, but one cannot sum the Loewner inequalities over all e without paying number of links or a justified collective comparison. A normalized sum of independent weak coordinates can have every single-link innovation tiny and still have order-one variance. In the continuum spatial volume grows like a^-3; summing the bound above is not a proof.

A promising next attack is the original vacuum marginal's collective conditional variance decomposition, with gauge/phase compatible blocks. If W is the actual low-energy/late source, identify a true G (or a collection with explicit overlap cost) such that its conditional innovation retains a uniform part of W's norm while the one-arm temporal likelihood remains affordable. A bounded l1-diameter per fibre is an explicit option; for coherent displacements over many links it may be too expensive. COL-02/COL-03 replace l1 costs by collective differential or l2 costs. No actual such collective uniform lower was obtained here.

For the fixed raw Wilson geometry at β=2.299188, the analytic c=sech²β≈0.03949. Compare directly with actual marginal one-link conditional variance, if it can be sampled, or use the two-arm local conditional law as a more conservative separately measured lower. Do not equate those two kernels. Exact single-link coefficient is independent of spatial volume, but no new Wilson production sampling performed.
