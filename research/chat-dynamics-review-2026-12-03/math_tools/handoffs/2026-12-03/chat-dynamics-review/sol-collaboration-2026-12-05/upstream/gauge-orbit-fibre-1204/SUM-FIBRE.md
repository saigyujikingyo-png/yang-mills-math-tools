# COL-26 — Exact sum-preserving two-slice fibre update and free-link spectral control

2026-12-04. Continues COL-24's quotient and PRE-02's Hermite necessary condition. Original physical loss d=<w,(I-P)w>. Different conditional update from COL-22 all-link auxiliary Gaussian and COL-18 path-product fibre. No uniform collective lower claimed.

## 1. True physical price one

For S=X+Y on the actual stationary ordinary pair and terminal seam Z=sqrt(beta) S+G, the observation is conditionally independent of w given S. Therefore
    d=E Var(w|S)+E Var(E[w|S]|Z).
For physical w, conditioning on S or on its even-star orbit label C gives the same conditional mean modulo the even group; hence the first expected variance is precisely ell_star in COL-24. Further conditioning on actual original outside variables yields any conditional fibre variance <=ell_star<=d.

For a central pair of unit quaternions x,y and s=x+y, let
    rho=sqrt(1-|s|²/4),   x=s/2+rho v, y=s/2-rho v,
where v lies in the unit S² in the real 3-plane s^perp. The degenerate cases s=0 and |s|=2 have measure zero in the actual smooth finite pair; assign regular versions there. Product probability Haar disintegrated at s is uniform v on this S² (orthogonal transformations fixing s act transitively). This is not Haar on an SU(2) link; it is the exact sum fibre.

Choose a spatial conflict-free edge color I and release both X0 and X1 links in I while fixing all other original times and other central pair edges, as well as each active sum s_e. The original conditional density before fixing sums is a product of tilted pairs
    exp(beta x·y+A·x+B·y),    |A|,|B|<=5beta
per active edge. Because x·y=|s|²/2-1 is fixed, its true sum-fibre conditional law is simply the independent tilted S² variables v_e with fields
    h_e=rho_e Proj_(s_e^perp)(A_e-B_e).
All other factors are constants. This update preserves S exactly and simultaneously changes the two adjacent physical slices. It costs no extra comparison coefficient because its conditioning contains S. In particular its compressed central conditional variance form T_sum,I satisfies
    0<=T_sum,I<=I-P.
Every actual physical w∈L², no derivative/degree requirement. Averaging fixed colors is legal, but not summing arbitrary forms. The unchanged S information can still carry most of the source variance; this is precisely the unresolved collective branch.

For an original plaquette sum M, conditioning on a conflict color makes M an affine linear sum over active x_e, with true quaternion coefficients l_e from the other central links. The conditional variance is exact:
    Var(M|sum,exterior)=Σ_(e in I) rho_e² l_e^T C_e l_e,
where C_e is the covariance of the tilted v_e in the three-plane. Let r=|h|, u3(r)=coth r-1/r (zero at zero). Tangent covariance u3/r and axial u3'(r)=1/r²-csch² r have continuous limits 1/3; in ambient R4
    C=(u3/r) Proj_sperp + (u3'-u3/r) hhat hhat^T.
Every first-order cross from plaquettes sharing an active link is included in l_e. Conditional independence removes different-edge cross terms only on the fixed color. Exact ideal sampler: choose axial coordinate v0 from density exp(r v0) on [-1,1] (inverse CDF), and a uniform circle in the complementary 2-plane. Set x',y' by the sum formula. This is an actual original-law two-slice move given its conditional exterior, not a modification of the action or a time evolution of the physical state. No conditional future source sampler obtained.

## 2. Free-link control of the entire sum-fibre observation spectrum

When A=B=0 in the single adjacent pair, both marginals are Haar, t=x·y has density proportional to e^(beta t) sqrt(1-t²) on [-1,1]. Write t=cos(2theta), theta∈[0,pi/2]. The sum direction is uniform and independent of theta. Conditional x lies on a latitude n·x=cos theta. By rotational invariance and the spherical harmonic addition formula on S³ (degree l normalized Gegenbauer U_l(cos theta)/(l+1)), the operator X->S->X has scalar eigenvalue
    lambda_l=E [sin((l+1)theta)/((l+1)sin theta)]²,  l>=0.
This is the actual observation of the sum, not the physical electric transfer multiplier u4_l. For l=0 lambda=1. For beta>0 and n=l+1>=2, expanding trig factors in the defining integral gives the exact expression
    lambda_l = beta/(n² I_1(beta)) [ I_0(beta)+I_1(beta)-I_n(beta)-(I_(n-1)(beta)+I_(n+1)(beta))/2 ].
At beta=0, lambda_l=2/n² for l>=1 by direct integration (lambda_0=1). For the fundamental l=1, lambda_1=(1+u4(beta))/2 exactly.

The universal free-link gap lower is obtained without special-function numerics. The normalized character is the mean of n unit phases exp(i(n-1-2j)theta). Group adjacent pairs; each pair's mean has magnitude cos theta. For n even the magnitude is <=cos theta; for n odd>=3 use convexity of squared norm of the paired means plus one remaining unit phase to get |mean|² <= ((n-1)/n) cos² theta+1/n. Thus 1-lambda_l >=(2/3) E sin² theta=(1-u4(beta))/3 for all l>=1. Earlier exact vMF bounds u4²<=1-3/(beta+4) and u4>=1-2/beta for beta>=2 give
    1/[2(beta+4)] <= gap of sum-observation <=(1-u4)/2<=1/beta   (beta>=2).
So the sum fibre sees all nonconstant free-link functions at the correct local O(beta^-1) scale. The lower also holds beta>=0. This is a useful exact control for a new physical-price-one fibre. It is NOT a uniform arbitrary-field pair bound, nor the interacting collective Wilson gap. General exterior fields break this rotational spectral decomposition; do not transplant it to the actual conditional star law.

## 3. Diagnostic and research use

The original stage question is whether a true normalized soft state can have both ell_star small and nearly complete retained variance prediction from the noisy star Gram. The new update directly tests the first obstruction, while COL-24/25 attack the second. On the same actual W_N and full mother Gram, measure T_sum,I using genuine independent conditional redraws, then independent future worlds to read W_N under changed X. Do not replace W_N with raw M or its square. This may reveal directions absent from central-only updates without multiplying an estimated auxiliary spectral gap.

For the finite numerical pilot, use the actual periodic action and local temporal gauge across four successive slices, and evaluate conditional variance of raw M exactly via the formula above. It is an implementation/geometry diagnostic, not the true ordinary Perron d; on a finite heat circle the terminal seam alone need not make X,Y independent. Full thermal matching and original target still required. No uniform sum-fibre coercivity, no new continuum proof.
