# PRE-02 — Mixed response Riccati identity and exact Hermite energy of a physical soft state

2026-12-04. Inspired by the actual proof techniques in [OpenAI family 093, symmetric tensor hierarchy](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-dimension-free-logarithmic-Sobolev-inequality-for-subgaussian-log-concave-measures-September-23-2026/build/sections/05-hierarchy.tex), [SK family 227 observation](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-spectral-gap-throughout-the-high-temperature-Sherrington-Kirkpatrick-phase-September-24-2026/build/sections/observation.tex), and classical Gaussian MMSE derivative identities (Guo–Wu–Shamai–Verdú arXiv:1004.3332; Dytso–Poor–Shamai arXiv:2104.01883). All elementary identities below rederived. No global log concavity or assumed auxiliary Gibbs gap. Same original finite physical Wilson representative as COL-21. This is preparation, not a proof of the uniform COL-23 upper.

## 1. Source-specific Riccati inequality, retaining the negative drift

Use original S=X+Y, observation Z_t=tS+B_t, E_t given its history. For real w centered and unit, m_t=E_t w, b_t=E_t S, v_t=Var_t(w), c_t=Cov_t(w,S) (column), C_t=Cov_t(S), and mixed centered tensor
    T_t=E_t[(w-m_t)(S-b_t)(S-b_t)^T].
For complex w use the same formulas with variance |w-m|² and Hermitian norms (c complex, C real PSD). The normalized posterior formula gives d E_t g=Cov_t(g,S) dI_t with I_t the innovation Brownian motion. Product rule gives
    d c_t=T_t dI_t-C_t c_t dt.
In particular with V=E v_t, R=E||c_t||² and g(t)=R/V,
    V'=-R,
    R'=E||T_t||_HS²-2 E[c_t* C_t c_t].
All identities at fixed finite box, bounded S and L² w, using Itô isometry/approximation (conditional moments square integrable; no high moments of w required for this calculation). V>0 for nonconstant w at finite t. Conditional joint Gram positivity gives c_t c_t*<=v_t C_t. Therefore
    E[c_t* C_t c_t] >= E[||c_t||^4/v_t]>=R²/V.
(Zero variance forces c=0.) This is the negative feedback missing in a pointwise operator norm estimate. We obtain
    g'(t)+g(t)^2 <= M(t):= E||T_t||_HS²/V(t).
Gauge invariance of the original pair and centered physical w gives c_0=0 exactly (a center sign at an endpoint of each edge), hence g(0)=0. Do not claim the tensor T_t is horizontal in both indices: second derivatives can have gauge-orbit curvature contributions.

Two useful exact sufficient conditions:
- If M(t)<=A² throughout, comparison of scalar Riccati equations gives g(t)<=A tanh(At), so d=V(beta)>=sech(A beta). The A=0 case is the constant-zero rate.
- Integrating g'+g²<=M and g(beta)>=0 gives int g²<=int M. Hence d>=exp(-sqrt(beta int M)). Thus int M<=(log(1/a)+C)²/beta would suffice for a common a-order physical loss.

Neither M bound is shown for real Wilson states. The latter criterion is not an estimate of the original K_w integral; it is an alternative route to the same physical objective. This method pays covariance generation (mixed third moments) rather than bounding every posterior eigenvalue. It makes explicit the negative damping that a naive absolute-value iteration loses.

## 2. Local tensor production is already bounded

Use PRE-01's fixed augmentation H, write u=E[w|H], m=E[S|H], d_m=m-E_t m, delta_u=u-E_t u. Let A_H=Cov(S|H), c_H=Cov(w,S|H) and
    T_H=E[(w-u)(S-m)(S-m)^T|H].
Exact centered expansion at fixed observation:
    T_t=E_t[T_H]+E_t[delta_u(A_H+d_m d_m^T)+c_H d_m^T+d_m c_H^T].
All matrices include actual full spatial cross terms. By independent tilted X,Y given H and w reading X alone, T_H has only the X contribution. Put U_e=X_e-E[X_e|H]. Conditional ANOVA of w under product X law:
- diagonal block E[(w-u) U_e U_e^T] reads only the singleton e component. Its Hilbert-Schmidt norm squared <= Var(w_e|H) E||U_e||^4. With mean magnitude r0 and axial variance sigma²<=1/4, E||U_e||⁴=(1-r0²)²+4r0² sigma²<=1.
- offdiagonal block e,f reads only degree-two component w_{e,f}. Cov(U_e⊗U_f)=Cov(U_e)⊗Cov(U_f)<=I/16, so squared norm <=Var(w_{e,f}|H)/16. Each unordered pair is counted twice.
Orthogonality therefore gives ||T_H||²<=Var(w|H), independently of links and degree. Jensen yields E||E[T_H|Z_t]||²<=ell<=d (PRE-01). Only the remaining displayed mixed terms are unbounded by this local estimate. Denote their integrated squared norm by B_mix(t). Minkowski gives
    M(t)<= (sqrt(ell)+sqrt(B_mix(t)))²/V(t).
The exact cross term E[c_H d_m^T] has HS norm <=sqrt(||Cov_t(m)||op E_t||c_H||²) by directional Cauchy on each row. The pair term delta_u(A_H+d_m d_m^T) still needs a genuine source-aligned latent second-moment bound. Do not replace it by a diagonal approximation; do not remove gauge-orbit directions from T without a differentiated Ward identity. This refines the isolation of the real nonperturbative obstacle.

## 3. All-order Gaussian Hermite energy identity (a distinct necessary low-band constraint)

At the actual seam use Z=sqrt(beta) S+G with G independent standard Gaussian. Let h(z)=E[w(X)|Z=z] and
    F(s)=E_G h(sqrt(beta) s+G).
By posterior formula for bounded signal at fixed finite volume, h is smooth with at most exponential-in-|z| growth for w in L²; the convolution and its derivatives are well defined in ambient space. For symmetric multivariate probabilist Hermite tensors H_k(G), Gaussian integration by parts gives
    D^k F(s)=beta^(k/2) E[H_k(G) h(sqrt(beta) s+G)].
Hermite orthogonality with ordered tensor indices yields the Parseval identity
    Var_G(h(sqrt(beta) s+G))
      = sum_(k>=1) beta^(-k)/k! ||D^k F(s)||_HS².
At beta>0, condition on the original full pair X,Y (G independent), then average:
    d=<w,(I-P)w>
      = E|w(X)-F(S)|²
        + sum_(k>=1) [beta^(-k)/k!] E||D^k F(S)||_HS².     (H)
All terms nonnegative; no expansion in small coupling. This is the source-specific version of the prediction hierarchy, not the log-concave paper's main theorem transplanted to Wilson. Complex by real/imag. F is gauge invariant under simultaneous spatial gauge action on the ambient S because h is invariant and G isotropic.

For actual unit w in H_phys<=E0, d<=1-e^-aE0. Thus w is close to the SAME gauge-invariant smooth function of S and for every k its entire ordered derivative HS energy <=k! beta^k (1-e^-aE0), without a volume factor. In particular this pays simultaneous high-order collective derivative tests, not merely each link separately. F(S) centered, by Jensen ||F(S)||_2>=1-sqrt(d). Small derivatives alone are compatible with very spread-out soft modes, and do NOT prove F(S) nearly constant.

Potential rigorous attack using (H): seek a relative derivative/anti-concentration estimate for the actual S law on gauge-invariant functions of this special smoothed form, or use the multiscale fibre decomposition to rule out such almost-flat collective functions. E.g. a Poincare constant <=C/(a beta) for the corresponding class would pay the first derivative term and imply a gap by elementary rearrangement; this conditional statement is not established. Need not prove a full auxiliary sampler gap. Higher derivatives may help stability of a polynomial approximation or exceptional-cell removal; do not assert analyticity implies an a-uniform approximation at growing dimension. No simulation/Lean/cold audit.
