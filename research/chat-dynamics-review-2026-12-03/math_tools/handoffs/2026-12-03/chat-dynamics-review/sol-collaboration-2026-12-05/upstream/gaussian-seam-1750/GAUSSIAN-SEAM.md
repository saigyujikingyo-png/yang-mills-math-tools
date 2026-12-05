# COL-21 — Exact Gaussian seam dual transfer and physical localization clock

2026-12-04. Motivation: [Chen–Eldan, Localization Schemes](https://arxiv.org/abs/2203.04163) and [Vairinhos–de Forcrand, Lattice gauge theory without link variables](https://doi.org/10.1007/JHEP12(2014)038). The general Gaussian observation, variance martingale and Hubbard–Stratonovich techniques are established mathematics; we derive their precise ordinary physical Wilson transfer use. No worldwide priority or uniform mass-gap claim. This is not a new RG action. Same finite-space ordinary Perron temporal-gauge representative as COL-01/02, with physical gauge restriction; do not identify arbitrary raw periodic traces with gauge-projected traces.

## 1. Exact half-kernel and full nonzero spectrum

Let x in (S³)^n be a central spatial link configuration, n=3V for a periodic cubic spatial box of side >=4. Haar probability dx. S_sp(x) is sum of spatial plaquette half traces. M(x)=exp(β S_sp(x)/2), K(x,y)=exp(β x·y), where x·y sums ambient R4 dot products. T=M K M. Overall positive scalars may be changed consistently without changing the physical normalized transfer. Let γ be standard Gaussian probability on R^(4n). For every x,y,
    K(x,y)=exp(-βn) ∫ exp(√β z·(x+y)) γ(dz).
Define the Hilbert–Schmidt operator from Haar space to Gaussian space
    A f(z)=exp(-βn/2) ∫ exp(√β z·x) M(x) f(x) dx.
Then T=A* A, and the new dual operator T_hat=A A* has positive kernel relative to γ
    T_hat(z,z')=exp(-βn)∫ exp(β S_sp(x)+√β(z+z')·x) dx.
No truncation. Both are positive trace class; nonzero spectra with multiplicities agree by the polar decomposition of A.

At a spatial vertex, gauge transforms act by left and right unit quaternion multiplication on all incident edges, hence by orthogonal transformations on each Gaussian quaternion. M is invariant, A intertwines the unitary gauge actions. Restrict A to the closed invariant subspaces: T_phys=A_phys* A_phys and T_hat,phys=A_phys A_phys*. Their nonzero spectra agree, including all physical sectors present in the ordinary physical transfer. The ordinary finite-space Perron vector is gauge invariant by strict positivity and simplicity in the unprojected temporal-gauge representative. No claim that the unrestricted auxiliary spectrum is physical. Trace equality holds for corresponding invariant traces of all positive powers, and the Gaussian gauge projector must be retained if using the dual periodic partition sum. A naive ungauged dual trace could include extra states.

This produces a physical dual representation whose kernel uses only an integral of ONE spatial Wilson slice in specified real external fields. It has no unknown Perron wavefunction in the unnormalized kernel. COL-22 gives an exact positive product-Haar evaluation via further local auxiliary variables, not an assumption that this spatial integral is easy.

## 2. Physical ground-state Markov representation: exact one-step conditional variance

Let Tψ=λ0ψ, ψ>0, ||ψ||_Haar=1. Put φ=Mψ, π(dx)=ψ² dx, ψ_hat=Aψ/√λ0, ν(dz)=ψ_hat² γ(dz). Define joint probability
    dJ(x,z)= λ0^(-1/2) ψ(x) A(z,x) ψ_hat(z) dx γ(dz).
Its marginals are π and ν by the eigenvector equation. Its conditional expectation Qw(z)=E[w(X)|Z=z] satisfies Q*Q=P, the ground-state transform of T/λ0 on L²(π); QQ* is the corresponding normalized dual Markov operator. The identity holds on the physical gauge-invariant spaces. Conditional law of X given z is proportional to φ(x) exp(√β z·x) dx.

Equivalently, the true adjacent-slice pair has law proportional to φ(x)φ(y) exp(β x·y) dx dy; conditional seam Gaussian z|x,y is N(√β(x+y),I). Given z, X,Y are independent copies of the same conditional law. Hence for any physical w in L²,
    <w,(I-P)w>_π = E_ν Var(w(X)|Z).
This is the real physical ONE-step energy loss, not I-P² or a fabricated auxiliary Markov gap. Conditioning further only decreases expected variance. The full link/auxiliary update COL-22 exploits exactly that direction.

## 3. A continuous exact clock for the collective nonperturbative obstruction

Hold the actual stationary pair law above fixed, and let S=X+Y (ambient vector in R^(4n)). Observe
    Z_t=t S+B_t, 0<=t<=β,
where B is independent standard Brownian motion. The posterior given the observation history depends only on Z_t; its density relative to the actual pair is proportional to exp(z·S-t|S|²/2). Since |X|²=|Y|²=n, this changes the interaction exponent from β X·Y to (β-t) X·Y plus z·(X+Y), up to a scalar. At t=β the posterior factors; Z_β/√β is precisely the seam Gaussian of §2 (β=0 trivial).

For a centered physical w write
    V_w(t)=E Var(w(X)|Z_t),
    R_w(t)=E ||Cov(w(X), S | Z_t)||².
The standard observation martingale identity (Chen–Eldan, continuous localization/variance conservation; alternatively conditional filtering and Itô isometry) is
    -V_w'(t)=R_w(t)  a.e.,
    V_w(0)=||w||²,   V_w(β)=<w,(I-P)w>.
For completeness, the conditional mean m_t=E[w(X)|Z_t] satisfies dm_t=Cov(w,S|Z_t)·dW_t with W the innovation Brownian motion dZ_t-E[S|Z_t]dt. Derive by differentiating the normalized posterior or by the usual constant-hidden-signal filter. Bounded S at finite n and w∈L² suffice for this L² martingale; real/imaginary parts for complex w. For nonconstant w, full positive posterior law at finite t gives V>0. Consequently there is an EXACT relative identity
    <w,(I-P)w>/||w||² = exp[-∫_0^β R_w(t)/V_w(t) dt].      (L)
For a frozen finite mother table W, use V(t) the complete conditional covariance Gram, R(t) the integrated Gram of the conditional covariance vectors, so -V'=R in Loewner form. A common R(t)≤k(t)V(t) yields V(β)≥exp(-∫k) V(0). Or on the fixed positive Gram support, -log det(V(0)^(-1/2)V(β)V(0)^(-1/2))=∫Tr(V^-1 R). Determinant cost can grow with source count; do not use it as a dimension-free full spectrum estimate.

Gauge symmetry matters. For each observation z, the scalar posterior mean m_w(t,z) is invariant under simultaneous spatial gauge action on z, and ∇_z m_w=Cov(w,S|Z_t=z). Thus this covariance vector is orthogonal to the tangent of the gauge orbit at z (for real and imaginary parts); project to the horizontal complement H_z. No derivative of gauge fixing, no need to select a global gauge section, and no assertion that this complement is a globally integrable coordinate system. For the full covariance bound only the horizontal susceptibility is needed, not the largest vertical direction. COL-23 separates a uniformly controlled local part from the collective part.

In particular if a unit centered actual physical state is supported in H<=E, (L) gives
    ∫_0^β R_w/V_w >= -log(1-exp(-aE)).
A common upper ∫R_w/V_w<=log(1/a)+C for the appropriate nonvacuum low band would exclude physical energies below a positive scale (for fixed units of a). The same can be used for actual normalized late source tables. On conventional β/log(1/a)≈11/(3π²), the required mean rate is of order 3π²/11, but this uses an independently matched physical trajectory. This is a reformulation and precise new target, NOT a proof of that upper. In particular a uniform spectral-independence bound of a different auxiliary sampler is not automatically an estimate for (L).

## 4. Gauge selection rule at the start of the clock

At t=0, for every centered gauge-invariant w, E[w(X) S]=0 exactly: multiply at one endpoint of a link by central -1. Moreover the off-link blocks E[w S_e S_f^T] vanish for e≠f, since for ordinary side>=4 distinct unoriented edges have at least one unshared vertex. On the same link invariance under independent endpoint SU(2) rotations makes E[w S_e S_e^T] a scalar multiple of I_4. With b_e=X_e·Y_e, |S_e|²=2+2 b_e, so
    E[w S_e S_e^T] = (E[w b_e]/2) I_4.
At fixed finite volume this gives the small-t expansion
    V_w(t)=||w||² - (t²/2) Σ_e |E[w(X) b_e]|² + o(t²).
Proof: let U=Z_t/√t. The posterior expansion of the centered mean is (t/2) Σ_ij E[w S_i S_j](U_i U_j-δ_ij)+O_L²(t^(3/2)); U=G+√t S, with G standard Gaussian independent of S. Bounded signal and L² w justify the expansion and dominated remainder at fixed n. Standard Gaussian second-chaos isometry gives the coefficient. This is a finite original-action constraint with no assumed gap or small β, but the remainder and sum are not uniform in n or cutoff. This identifies the leading physical localization response as the true electric plaquette overlaps (not single-link gauge orientations). Do not infer later variance retention from the vanished first derivative.

## 5. Negative control and scope

Even with the exact same Gaussian seam algebra a collective binary pair x,y=±u, |u|²=n, with equal prior weights and exp(β x·y), has physical centered eigenvalue tanh(β n) and D1=1-tanh(β n)≈2 exp(-2βn). Its posterior factors at t=β and (L) has integrated cost -log D1≈2βn. Exact positive Gaussian factorization and local coordinate smoothness alone do not bound the collective information. This is an algebraic countermodel, not gauge Wilson or a gaplessness result for it.

All finite ordinary physical equalities use the already identified true transfer, not an auxiliary heat circle with arbitrary raw endpoints. The stochastic localization clock does not require the physics to be perturbative or the spatial posterior to be log concave. The missing uniform nonperturbative covariance bound remains. No Lean, independent analytical audit, continuum matching or actual physical mass proof in this note.
