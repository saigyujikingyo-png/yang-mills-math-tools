# COL-24 — Exact gauge-star orbit channel and source-aligned physical variance

2026-12-04 UTC. Formal nonperturbative attack after localization-prep-1204. Uses the genuine ordinary finite-space SU(2) Wilson Perron pair from COL-21, not an arbitrary thermal trace. Inspiration: compact-group Gaussian orbit estimation (https://pmc.ncbi.nlm.nih.gov/articles/PMC12382280/), Chen–Eldan localization (https://arxiv.org/abs/2203.04163), OpenAI family 093 prediction and covariance observations, family 119 common-output reserve, family 140 exact posterior replicas. Orbit likelihoods and conditional variance identities are standard tools; the specific quaternion gauge-star use below is rederived. No worldwide originality or uniform gap claim. Keep the original COL-23 K_w target distinct from the new quotient rate.

## 1. One whole parity of the gauge group can be removed exactly

Work on an even-sided periodic spatial cubic lattice (all sides >=4). Let S=X+Y, ambient quaternion signal of the actual stationary physical pair. Under simultaneous spatial gauge action on the full path, w(X) is invariant and S transforms as a link. Every edge has exactly one even endpoint. Orient every edge out of its even endpoint, conjugating the quaternion for a reversed edge; apply this fixed orthogonal coordinate change also to z and Gaussian noise. The edges of the star of an even vertex v are disjoint from all other even stars. There are six edges per star. The independent gauge rotations at the even vertices act by common left multiplication of every quaternion in the corresponding star.

For the original star signal s_v=(s_e), let L_s:R^4->R^24 map a to (a s_e)_e. Its Gram satisfies
    L_s^* L_s = r_s² I_4,  r_s²=Σ_e |s_e|²<=24.
Let C_s=L_s L_s^*, a positive rank-four matrix for r_s>0 (zero if r_s=0), with nonzero eigenvalues all r_s². This matrix is invariant under the even gauge action. It separates the orbits: its block (e,f) is right multiplication by conjugate(s_f)s_e. Equal matrices give equal |s_e| and all these products; choose one nonzero s_f, align it by a left unit quaternion, and the products then determine all other s_e. No nonzero edge assumption needed on a zero star. Write C=(C_v) for the full even-star orbit label, a deterministic function of S. This is a partial gauge quotient, not invariant under every odd-vertex gauge transformation separately. The full physical source is invariant under both parities.

The actual hidden path law is invariant under the even subgroup. Conditional on C and any even-invariant hidden quantity (in particular w(X)), S has the product of uniform Haar orbit laws, because C fixes its orbit and invariant probability on that compact homogeneous orbit is unique. This can also be proved by averaging any bounded test over the independent even-site Haar rotations before disintegrating. Thus the exact isotropic physical observation Z_t=t S+B_t has the Markov factorization w -- C -- Z_t. Conditional on C, its star observations are independent even if the original C variables are highly correlated. This is *conditional observation* independence, not independence of C under Wilson.

## 2. Explicit positive local likelihood and exact relative replica kernel

For t>0 put U=Z_t/sqrt(t). Relative to independent standard Gaussian star reference, the density given C is the product over v of
    L_C(U_v)=exp(-t r²/2) Z_4(sqrt(t)|L_s^* U_v|),
where Z_4(h)=∫_S³ exp(h q0)dHaar, and |L_s^*U_v|²=U_v^* C_v U_v. This follows by integrating the Gaussian likelihood over an actual Haar unit quaternion on the orbit. Formula also gives the constant density 1 if r=0. The local conditional mean of S at z=Z_t is
    b_v(C,z)= [u_4(|L_s^*z_v|)/|L_s^*z_v|] C_v z_v,
with u_4=Z_4'/Z_4 and ratio 1/4 at zero. Its z_v Hessian/derivative is L_s Cov(q|C,z) L_s^*<=C_v/4, from the exact tilted S³ covariance. It is an explicit local function of the Gram label and observed field. Its magnitude is <=r.

For two fixed star shapes s,s', independent orbit rotations and Gaussian integration give
    ∫ L_C L_C' dγ = Z_4(t |Σ_e s'_e conjugate(s_e)|)
                    = Z_4((t/2) sqrt(Tr(C C'))).
Indeed L_s^* L_s' is right multiplication by the indicated quaternion, with all four singular values equal to its norm; averaging the two unit rotations gives Z_4. The overlap is exact, all signs and cross terms retained, and the result tensorizes as a likelihood kernel for the entire observation. In particular χ²(L_C γ|γ)=Z_4(t r²)-1. By the positive Bessel series,
    Z_4(h)=Σ_(k>=0) (h²/4)^k/[k!(k+1)!] <= exp(h²/8)
since (k+1)!>=2^k. These are unnormalized reference likelihood identities. Computing the actual posterior needs the true mixture denominator ∫L_C dμ(C); replacing it by one or multiplying a minimum global denominator would be invalid/volume-expensive.

## 3. Exact source-relative loss, with no local gauge-orientation price

For centered unit w put u(C)=E[w|C], ell_star=E Var(w|C), B(t)=E Var(u(C)|Z_t). The Markov factorization gives
    V_w(t)=ell_star+B(t),
    Cov(w,S|Z_t=z)=Cov(u(C),b(C,z)|Z_t=z).
No term from the fluctuation inside the even-star gauge orbits occurs. This is true even if u is not a local function or is unbounded L². It is a different augmentation from COL-23, not an assertion that ell_star equals its ell or that the two K's are ordered.

Let H_z denote the full gauge-horizontal projection. The source covariance is horizontal, as in COL-21. Define k_star(t)=E||Cov(u,b|Z_t)||²/B(t) if B(t)>0, and K_star(t)=E[||H_z Cov(b|Z_t) H_z||op Var(u|Z_t)]/B(t). Then k_star<=K_star, and -B'=k_star B by the actual localization martingale. Unless u is constant, B>0 at every finite t by strict Gaussian likelihood. Since d=V_w(beta)=<w,(I-P)w>, 
    0<=ell_star<=d,
    d=ell_star+(1-ell_star) exp[-∫_0^beta k_star(t)dt].
The constant-u case has d=1. Thus a common ∫K_star<=log(1/a)+C or aligned version would suffice, with *no* extra beta/4 or log beta local penalty. This is not the original K_w inequality and is not a proof of the new bound. It makes the collective variables explicit rank-four shapes, removes local gauge orientation exactly, and leaves their true correlated posterior law as the remaining nonperturbative input.

The exact mixed tensor now also has a simpler form. With posterior means u0,b0, 
    T_t=E[(u-u0){A_C(z)+(b-b0)(b-b0)^*}|Z_t=z],
where A_C=Cov(S|C,z) is block diagonal over stars. There are no within-orbit mixed tensors/cross terms involving w, since w and S are conditionally independent given C,z. A_C<=diag C_v/4, but covariance of u with A_C across different labels can be collective. Do NOT bound its HS norm by a volume-independent constant solely from the per-star bound.

At t=0 the original COL-23 terminal conditional m_H transforms covariantly under all gauge rotations (choose its equivariant version). Gauge center flips at a vertex annihilate distinct-edge covariance blocks, and full independent endpoint rotations force each same-edge covariance scalar, with E||m_H,e||²<=4. Hence Cov(m_H)<=I at t=0, so original K_w(0)<=1. In the quotient formula b(C,0)=0, K_star(0)=0. These are true dimension-free initial POINT estimates, not uniform-in-volume control on a time interval. The shared-radius negative control in §5 explains why the latter cannot be inferred.

## 4. A new actual block price at early precision (and a geometric all-precision price)

For a single star with arbitrary prior on C (including any actual conditional prior), a centered f of the hidden star label has
    ||E[f|U]||² <= exp(12t)(Z_4(24t)-1)||f||².
Proof: L_C>=exp(-12t) since Z_4>=1. In the integral for the conditional mean's squared norm, use f centered to subtract 1 from L_C, use Cauchy over the prior, and integrate the exact χ² kernel above. This also applies if f reads hidden variables beyond C: project to C first. For 0<=t<=1/48 the bound is <=(4/3)(1/31)=4/93, using exp(x)<=1/(1-x) for 0<=x<1. Thus the local posterior retains at least 89/93 of the original conditional variance, independently of all external fields. This is O(t²) information loss, not O(t); the orientation average is essential.

For any precision t, the affinity of the two local conditional observation distributions (relative to any common dominating measure) is at least
    exp[-t d_orb(s,s')²/8],
    d_orb²=r²+r'²-2|Σ_e s'_e conjugate(s_e)|.
Couple their independent Haar rotations by the optimal fixed alignment and use concavity of sqrt plus Gaussian affinity exp(-distance²/8). The formula for the minimum follows from quaternion scalar product maximization. For the Bayes posterior variance kernel κ(s,s')=∫ p_s p_s'/p_mix, Cauchy gives κ>=affinity². Therefore expected posterior variance of any f(s) is at least the nonnegative weighted pair difference form
    1/2 ∫∫ |f(s)-f(s')|² exp[-t d_orb²/4] dμ(s)dμ(s').
The same argument on arbitrary hidden states uses f of that hidden state and the conditional observation density determined by C. Since d_orb²<=48, universal lower price e^(-12t); the actual pair-weighted distance is much more informative. No free improvement of the exponential for arbitrary priors at large t.

Actual Wilson aggregation: select a set of even stars so no spatial plaquette reads links from two selected stars. Such sets are colors of a finite-degree conflict graph (each star has six edges, each edge belongs to four spatial plaquettes, each plaquette has at most one other even star; degree<=24, hence 25 colors suffice). For each selected star choose an anchor edge at outside time -1, orient it out of the even vertex. If its quaternion is a_v, write every star edge at all times as a_v times its normalized coordinate. This uses only the selected even subgroup and no global gauge fixing. Freeze all exterior normalized coordinates (outside the active X,Y pair), plus all nonselected star original variables. Call that exterior F. The simultaneous gauge invariance implies the a_v are independent Haar, independent of the full normalized variables. Conditional pair law in normalized coordinates, given F, is the actual Wilson density from the two spatial slices, their electric bond and fixed time neighbors. It factorizes over selected stars, since no plaquette touches two of them, and a physical w is independent of the anchors. Other observed star variables are independent of active pair variables given F. This argument can be made on a finite segment of the stationary path; Perron endpoint factors cancel in the interior conditional density. All nonselected variables can be kept in original coordinates because disjoint even stars are unaffected by the selected rotations.

Let T_star be expected variance of w under this exact star-pair conditional law (given F), compressed to the central physical space. The above arbitrary-prior star channels, tensorized over independent selected stars under F, give
    V_w(t) >= E Var(w|F,Z_t) >= c_star(t) <w,T_star w>,
    c_star(t)=max(e^(-12t),[1-exp(12t)(Z_4(24t)-1)]_+).
In particular V_w(t)>=89/93 <w,T_star w> for t<=1/48. At t=beta this directly prices the original D1, not an auxiliary mixing assertion; the conservative large-beta coefficient is generally too weak for the desired physical scale. The weighted orbit-distance form per star is a sharper comparison when the real source pair variation is localized. No uniform collective T_star lower, no independence across different colors, no assumption all star labels are independent.

## 5. Required negative control

Symmetry and the t² local estimate cannot by themselves bound a global early-time interval. An abstract gauge-orbit signal can share a binary hidden bit across M independent stars, with different fixed radii r0,r1 (e.g. 0 and 2 on one edge per star), Haar orientations independent conditional on the bit. Conditional on the bit, U_v are independent Gaussian orbit mixtures. The statistic sum |U_v|² has conditional means differing by M t (r1²-r0²) and variance M(2*24+4t r_b²). Midpoint classification has error O(1/(M t²)) by Chebyshev; at t=M^-1/4 it tends to zero. Thus the bit is recovered almost perfectly while every individual star has vanishing information and zero first-order response. This is an abstract observation control, not an actual Wilson low-energy eigenstate. It demonstrates why genuine conditional shape correlations must be paid. No uniform COL-23 original K estimate obtained.
