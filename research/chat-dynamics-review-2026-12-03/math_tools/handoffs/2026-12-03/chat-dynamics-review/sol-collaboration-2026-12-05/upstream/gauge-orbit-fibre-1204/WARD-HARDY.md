# COL-25 — Ward–Hardy control of gauge-orbit mixed tensor production

2026-12-04. Formal attempt to pay part of the actual mixed tensor production in PRE-02. Combines compact quaternion gauge symmetry, radial weighted integration by parts (classical radial Hardy technique; see https://www.math.lsu.edu/~imichael/GLMP-RadialHardyLogs.pdf, introduction), and the source-specific Riccati negative drift. Same ordinary finite-space Wilson pair, even spatial side lengths >=4, actual isotropic observation Z_t=tS+B_t. No global posterior log-concavity, no small coupling assumption. The horizontal projection below is for the EVEN vertex subgroup, not the entire gauge group; cannot silently replace it by the smaller full horizontal projection. This is a real volume-independent upper of the eliminated part of the mixed tensor, not a proof of the remaining part or original COL-23 K target.

## 1. Differentiated Ward identity with an exactly diagonal orbit metric

Let h_t(z)=E[w(X)|Z_t=z] for physical gauge-invariant w (centered unit L²), c=grad_z h_t, T=Hess_z h_t, C=Cov(S|Z_t). Here c is the mixed covariance and T is precisely the centered mixed third tensor of PRE-02 (by differentiating normalized Gaussian likelihood twice). At fixed finite n,t>0 these are smooth, with integrability from bounded S and Gaussian observation tails. Treat complex w by real/imaginary parts.

Orient even stars as COL-24. For imaginary unit quaternion basis i,j,k let A_{v,j} denote skew operator of left multiplication on star v (zero elsewhere). Invariance of h_t under these rotations implies
    c·A z=0,     T A z=A c.
The latter follows by differentiating the first with respect to all z and using A^T=-A. For a given even v the three vectors A_{v,j}z have equal norm r_v=||z_v|| and are orthogonal; different v have disjoint support. At r_v>0 normalize them to an orthonormal family. At t>0 the exceptional r_v=0 has probability zero. Let V_E be projection onto this vertical subspace and H_E=I-V_E. Thus EXACTLY
    ||T V_E||_HS² = 3 Σ_v ||c_v||²/||z_v||².          (W)
No pseudoinverse of the full gauge-orbit Gram, no estimate of a global covariant Laplacian. The equality already captures every even gauge vertical column and its image in all output coordinates. T need not be horizontal in both slots; incorrectly discarding its vertical columns would omit (W).

## 2. Radial weighted Hardy inequality under the actual observed measure

At fixed t>0 the actual observation density on R^(4n) is proportional to
    exp(-|z|²/(2t)) Psi_t(z),
    Psi_t(z)=E exp(z·S-t|S|²/2).
log Psi_t is convex by Hölder or its covariance Hessian. The center -1 gauge action at even v flips all coordinates z_v and leaves the others fixed. Hence log Psi_t is an even function of z_v; along every ray in this star its radial derivative is nonnegative. In particular
    (z_v/||z_v||²)·grad_v log p_t(z)>=-1/t.
This is an actual inequality for the genuine full observed law. It does NOT assert log concavity of p_t or any of its conditional laws.

The star dimension D=24. Integrate the divergence of z_v/||z_v||² against |c_v|² p_t. Let
    I_v=E||c_v||²/r_v²,
    J_v=E|| (partial_(r_v) c_v)||²,
    R_v=E||c_v||².
Then
    22 I_v <= 2 sqrt(I_v J_v)+R_v/t.
At the origin c_v=0 by evenness and is smooth in z_v; integration by parts with radial cutoff near zero and Gaussian tails at infinity is justified. For finite-volume L² w, normalized posterior and its derivatives have at worst exp(O(|z|)) growth by bounded S; all required integrals finite. Applying Young with coefficient 11 gives
    3 I_v <= (3/121) J_v + (3/(11t)) R_v.
Each radial unit vector z_v/r_v is in H_E, and these radial vectors are mutually orthogonal. Also partial_r c_v is the star-v output block of T(z_v/r_v). Consequently Σ J_v<=E||T H_E||_HS². Summing (W):
    E||T V_E||_HS² <= (3/121) E||T H_E||_HS² + (3/(11t)) R(t).   (H)
This is the new genuine nonperturbative bound. The factor is independent of spatial size, beta and source polynomial degree. It is valid even for highly correlated observed fields. It pays the apparent singularity at a small gauge orbit radius by the actual horizontal radial derivative rather than a minimum orbit singular value. Either even or odd parity may be used, but summing the two projections does not control their span without an angle estimate. No claim that full vertical production is paid by (H).

## 3. Fuse with PRE-02 negative drift, with actual scale exponents

For V=E Var(w|Z_t), R=E||c||², g=R/V, PRE-02 gives R'=E||T||²-2E c*C c and E c*C c>=R²/V. Using (H) and orthogonal splitting on the input slots yields
    g'+g² <= (124/121) M_E(t)+(3/(11t)) g,
    M_E(t)= E||T H_E||²/V.
At t=0, c_0=0 by gauge invariance, and at fixed finite volume g=O(t), using the finite mixed moment at zero and smooth filtering calculus. Thus t^(-p)g→0 for p=3/11<1. Multiply the Riccati inequality by t^-p, integrate with this initial boundary and drop the nonnegative final boundary:
    ∫_0^beta t^-p g² dt <= (124/121)∫_0^beta t^-p M_E(t)dt.
The resulting actual physical loss bound is
    d=<w,(I-P)w> >= exp[-sqrt( (124/121) beta^(1+p)/(1+p) * ∫_0^beta t^-p M_E(t)dt)].
All time singularities displayed explicitly. This is a source-dependent estimate, not a worst signal covariance bound.

For a hypothetical uniform M_E(t)<=121 A²/124, one gets g'+g²-pg/t<=A². First g(t)<=A² t/(1-p). At t=1/A this is <=2A. For t>=1/A, the function h=A+1/t is a supersolution, since h'+h²-ph/t=A²+(2-p)A/t-p/t²>=A². Comparison gives g<=h. For beta>=1/A, ∫g<=1/[2(1-p)]+A beta-1+log(A beta)<=A beta+log(1+A beta). For beta<=1/A the initial bound alone gives ∫g<=A beta. Thus
    d>= exp(-A beta)/(1+A beta).
A=0 gives g=0 and d=1 by the integrating factor. Along the usual matched beta~(11/(3pi²)) log(1/a), a strict margin A<3pi²/11 would be enough to contradict a normalized actual nonvacuum soft state at bounded physical energy. This requires the independently matched actual beta trajectory and the uniform M_E estimate; neither is proved here. At the critical coefficient one must separately pay logarithmic corrections. The bound does not establish the original stronger int K_w target.

## 4. What is actually paid and what remains

The even gauge-orbit curvature part of the mixed third tensor is now controlled with no volume factor under the true observed probability. The remaining M_E contains physical collective directions and odd gauge directions not removed by this quotient. COL-24's exact likelihood and star Gram variables give a natural representation of its horizontal derivatives. The original full covariance target K_w may still be too strong (PRE-04 spectator example); do not infer failure of mass from failure of K_w. No assumption of positive curvature, random-matrix spectral edge, decay of spatial correlations or source-weighted exceptional bounds. Need a genuine uniform upper on M_E or K_w/k_star. No Lean or independent cold audit.
