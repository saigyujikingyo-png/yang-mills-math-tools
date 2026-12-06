# COL-93–95 — exact mesoscopic seam, whole-source clock comparison, signed far response and the original Perron locality constraint

2026-12-06 UTC. Parent 3a071acc0250a9a0032c15a8351213937c99605e (COL-90–92, actually read MATH.md and review); earlier COL-87–89 at eb9b81725c39757643b3af0014ae2e69334e0010; Fable 189a7a0fd10281102aae72adf588affe071018b5; parallel PR #1 128b02f6eb548897ac61da12434bedba21ef8d37. Read actual latest PR comments, Fable second report's status, the prior random-precision proof, the full-observation relative Schur price, the PR signed/PROOF.md, orbit/PROOF.md and INTEGRATION.md. The Fable branch has not advanced at this round's last check. This packet targets the remaining retained collective production directly; it joins two existing proof routes and excludes one exact redundancy mechanism from the class of uniformly close original Wilson Perron amplitudes. It does NOT bound the actual full retained collective margin, prove a mass gap, or establish continuum existence. No new Wilson production, Lean, independent cold audit, or other-session invocation. The finite-control claims below are scoped.

## 0. Common genuine physical law

Use ordinary SU(2) Wilson stationary raw temporal path, actual spatial gauge-invariant Perron amplitude phi=M psi, positive self-adjoint Markov transfer P on L²(pi), centered physical sector as in COL-90. With normalized electric K_beta, the actual adjacent density is proportional to phi(X) phi(Y) exp(beta sum_e X_e dot Y_e). For an integer s, D_s=I-P^s, d_s(w)=<w,D_s w>. All raw conditional adjoints are followed by the actual invariant/vacuum projection when interpreted as slice operators. Set a correctly matched physical grid spacing a, eventually as->0, beta->infinity. No phase or continuum matching is presumed proved. Real sources suffice; complex sources follow by splitting real and imaginary parts for quadratic gap tests.

## COL-93 — exact symmetric-arm seam and a bounded log-clock price for the entire omitted source

### 93a. The true s-step clock

For odd s=2r+1 use the SAME stationary path at integer times -r,...,r+1, and the normalized real centered source ||w||²=1:
    U_s=(w(X_-r)+w(X_(r+1)))/2.
Gaussian marks observe only the CENTRAL actual pair X=X_0,Y=X_1, S=X+Y, with independent per-link precision tau_e in [0,beta]. The marks are independent of the arms given this central pair. Set v=P^r w and U_v=(v(X)+v(Y))/2. True path reversibility and the Markov property give
    E[U_s | X,Y]=U_v,
    E Var(U_s | X,Y)=(1-||v||²)/2=:f_s.
Indeed the two arms are conditionally independent, and the backwards conditional transfer is P. For every vector tau, including endpoints, total conditional variance then yields
    V_s(tau):=E Var(U_s|tau,Z)=f_s+V_(U_v)(tau).           (93.1)
Here tau may be deterministic, or independent random precision disclosed as data. The source-arm residual is orthogonal to the entire observation and has exactly the displayed variance; it is not a guessed coarse-scale loss. At tau=beta on all edges, the actual central posterior consists of iid X,Y, because the Gaussian likelihood cancels the original beta X·Y. The two arms then have iid endpoint laws conditional on Z_beta (not conditional on S). Hence
    V_s(0)=1-d_s/2, V_s(beta)=d_s/2,
    d_s=1-||P^r w||²+d_1(P^r w).                         (93.2)
Both statements also follow by substituting the original one-step seam identity into (93.1). This keeps the exact Perron normalization and the original physical time s; no new coarse Markov transfer substituted.

For any independent monotone precision schedule from the zero vector to beta vector (in particular the logistic schedules of COL-88 or 94), let bar V_s(u)=E_tau V_s(tau(u)). Define J_s=int_R -bar V_s'/bar V_s du. By the endpoints,
    J_s=log((2-d_s)/d_s), d_s=2/(1+exp J_s).              (93.3)
Finite-cutoff d_s>0 on nonconstant physical w. Since 0<=P<=I, I-P^s<=s(I-P). A uniform J_s<=log(1/(as))+C implies d_1/a>=2/(as+e^C), and a positive lower on the finite-lattice physical gap liminf as->0. This is conditional on volume/trajectory quantifiers. For a fixed P eigenvector, d_s=1-rho^s. If s d_1->0, the change J_s-J_1=-log s+o(1) (asymptotic by elementary geometric sum), so a logarithmic change of the physical target is necessary. Even s can be handled by choosing a nearby odd lag. Here use s=4Bk+1 and T=s+1 in COL-91 rather than 4Bk. Its proof only needs s>=4Bk; cap/count and exterior error budgets use the actual T, with the mesh adjusted as in COL-91. All-label C_beta is unchanged as a bound, C_beta<=exp(1/(2beta))/(1-2^-k)->1. This odd-lag choice is our explicit convention.

### 93b. Whole-source comparison without paying its Hessian terms

Use the FULL unpruned finite observation B_obs from COL-91, on the actual reflected slab with endpoints/source at t=1,T (translate the above time indices). Its endpoint loss bounds are
    E Var(w(X_1)|B_obs), E Var(w(X_T)|B_obs) <= C_beta d_s.
Convexity for the half-sum gives E Var(U_s|B_obs)<=C_beta d_s. Let U_L=G_path E[U_s|B_obs], U_E=U_s-U_L, where G_path averages the genuine simultaneous spatial gauge action on the actual path. It is orthogonal and fixes U_s, so ||U_E||²<=C_beta d_s. U_L is invariant and in the finite linear span of gauge-averaged label indicators; it need not itself be a raw-label function. Centering is preserved. No use of discarded-label additive epsilon from (92.2).

For every (disclosed) precision law and u, the residual conditional projection is a contraction. Thus
    |sqrt(bar V_s)-sqrt(bar V_L)| <= sqrt(C_beta d_s).
Writing V_reg=bar V_L+C_beta d_s, and using bar V_s>=d_s/2 along the actual monotone schedule,
    (1/2)bar V_s <= V_reg <= (2+6 C_beta)bar V_s.         (93.4)
First inequality follows from bar V_s<=2 bar V_L+2 C_beta d_s. Second from bar V_L<=2 bar V_s+2 C_beta d_s. Consequently the log-variance integrals differ by at most
    |J_reg-J_s|<=log(4+12 C_beta),                      (93.5)
because the ratio V_reg/bar V_s is in the same positive interval at both endpoints. For C_beta<=2 the bound is log28. This is an O(1) difference even if the omitted source has arbitrarily many chaos orders and arbitrarily large unweighted derivatives. It does NOT assert a pointwise signed decomposition, nor control the integral of the absolute rate difference. It avoids needing that stronger statement in the fixed retained-source clock route. The regularizer is the actual physical quadratic form C_beta D_s(w), not a fixed target as substituted for d_s. Such a substitution would hide a very soft source.

A sufficient unregularized test avoids even this unknown scalar regularizer. If C_beta d_s<=bar V_s(-infty)/4, then bar V_L(-infty)>=bar V_s(-infty)/4 and bar V_L(+infty)<=(2+4 C_beta)bar V_s(+infty). Therefore
    J_s <= J_L+log(8+16 C_beta).                        (93.6)
For C_beta<=2 and d_s not satisfying this premise, d_s is already bounded below by 1/(4C_beta+1/2), more than sufficient at as->0. Thus an upper on the actual retained unregularized J_L with the critical slope suffices for a uniform physical gap. A bound on ALL sources in the finite gauge-averaged label span is stronger than one restricted to the image of the true physical U_s map; a failure outside this image need not refute the physical route. Nonconstant retained sources have strictly positive posterior variance at finite cutoff, since positive Gaussian likelihood is equivalent to the prior. Constants can be removed. The regularized comparison (93.5) is two-sided and all-source; (93.6) is one-sided on the potentially soft class. Neither makes the retained clock automatically small.

This connects the all-label GCCR with the exact central seam, even though the label window is much longer than one step. The relative Schur price (92.5–6) is still available as an alternative sufficient test. No requirement to prove two separate physical gaps.

## COL-94 — local signed production is exactly a bounded-degree precision score; a far-only matrix barrier

### 94a. Better-tail independent clock, exact finite parametrization

At fixed tau use the genuine posterior h=E[U|tau,Z] for any real gauge-invariant square-integrable path source U, c=grad_z h, T=Hess_z h, C_post=Cov(S|tau,Z). Define R_l(tau)=E|c_l|², H_le(tau)=E||T_le||², and D_le(tau)=E[c_l^T C_post,le c_e]. (We use D_le only for this signed covariance block, not the physical D_s.) From the actual per-edge innovation identity of COL-88,
    partial_(tau_e) V_U=-R_e,
    partial_(tau_e) R_l=H_le-2D_le.                    (94.1)
All terms are integrable at fixed finite cutoff (bounded S and U L²). In particular R_l<=4 Var U, and conditional cumulants yield bounded E||T_le||² at fixed tau. These are not uniform full-volume sums.

Use an independent logit-Beta(2,2) offset Y_e: sigma(Y_e) has density 6x(1-x) on [0,1], i.e. f(y)=6 sigma(y)^2(1-sigma(y))^2. This replaces the logistic offset density of COL-88 for this round; no statement that intermediate laws are identical. Choose
    tau_e(u)=beta sigma(u/beta+Y_e), v_e=tau'_e=(tau_e/beta)(1-tau_e/beta).
Define b(u)=sigma(u/beta)(1-sigma(u/beta)), theta(u)=beta sigma(u/beta), theta'=b, int_R b=beta. The actual physical endpoint tau->beta remains exact. For the density p_u of each tau coordinate, k=e^(u/beta), x=tau/beta, D=k+(1-k)x,
    p_u(tau)=6 k² x(1-x)/(beta D^4),
    a_e(tau_e,u)=partial_u log p_u(tau_e)=(4 x/D-2)/beta.
The independent time score a_e has zero mean and |a_e|<=2/beta. The continuity equation partial_u p_u+partial_tau(v p_u)=0 and boundary flux v p_u=0 follow by differentiating the exact formula. Rates are own-coordinate functions only. In the forward derivative formula, acceleration is A_U=E_tau sum_l v_l partial_tau_l v_l R_l with |A_U|<=bar R/beta, bar R_l=E_tau v_l R_l, bar R=sum_l bar R_l.

The improved offset tails are used for the initial comparison, not to create physical decay. For every offset v_e/b<=exp(|Y_e|); the latter has finite expectation (E exp(Y)=E exp(-Y)=2). For invariant U, at zero precision Cov(U,S_e)=0 by a local center gauge sign flipping that link, so R_l(0)=0. Continuity of R_l at zero follows for bounded U by the positive Gaussian likelihood in standardized coordinates sqrt(tau) S+G, and then for L² U by truncation and the uniform per-edge variance inequality. Dominated convergence at fixed cutoff gives bar R/b->0 as u->-infty. Thus for a nonconstant U, with bar V=E_tau V_U, g=bar R/bar V,
    G=g/b ->0 at the initial endpoint.                  (94.2)
Same holds with a positive constant variance floor added. No uniform convergence rate in volume required for a barrier imposed at every u. At +infty G is finite at each fixed cutoff by the same relative-rate bound and positive terminal variance (or the positive floor). Do not assume a finite physical width in the infinite-u clock without the explicit b parametrization.

### 94b. Entire local signed tensor and acceleration, no positive-Hessian overpricing

Choose fixed sets N_l of links including l itself, each of size<=D0, e.g. graph distance R cutoff with D0 fixed independent of volume. The mask may be asymmetric; all terms are ordered. It must be independent of u and the random precisions. Write
    F_U(u)=sum_l sum_(e notin N_l) E_tau[v_l v_e (H_le-2D_le)].
This far signed term uses the full block tensor, not a separately projected horizontal tensor. We avoid double counting any vertical piece in COL-88. Integrate (94.1) by parts in the e-th independent precision, using the zero boundary flux. For l!=e,
    E[v_l v_e partial_tau_e R_l]=E[v_l R_l a_e].
For l=e an additional -E[v_l partial_tau_l v_l R_l] appears; the true acceleration A_U cancels it because every diagonal is in N_l. Therefore the exact normalized response equations are
    bar V'=-bar R,
    bar R'=N_U+F_U,
    N_U=E_tau sum_l v_l R_l sum_(e in N_l) a_e,
    |N_U|<= (2D0/beta) bar R.                          (94.3)
In particular the whole local signed production including acceleration, all chaos orders and mixed blocks has price O(D0/beta) times bar R, rather than the O(D0) positive Hessian bound. The equation is after averaging independent precisions, not a pointwise-in-z or synchronous statement. It does NOT discard the negative drift in the far term. This is a direct exact cancellation of the local signed terms and a falsifiable far response test.

More explicitly the far term itself has the exact expression
    F_U=E_tau sum_l v_l R_l sum_(e notin N_l) a_e.        (94.4)
No Hessian calculation or posterior covariance inverse is needed to evaluate it: only the integrated first-derivative response R_l as a function of the precision vector. For bar R_l>0 let nu_l,u be the response-weighted precision probability with density v_l R_l/bar R_l relative to the actual product precision law. Set omega_l=bar R_l/bar R. Then
    F_U/bar R=sum_l omega_l sum_(e notin N_l) E_(nu_l,u) a_e.
This isolates precisely the remote response influence. Since E_p a_e=0 and |a_e|<=2/beta,
    |F_U|/bar R <= (4/beta) sum_l omega_l
                 sum_(e notin N_l) TV((nu_l,u)_e,p_u).  (94.5)
This is a possible diagnostic, not a proved decaying correlation estimate. Directly using the number of remote links in this bound costs volume. No assertion of far factorization in the genuine Wilson posterior. In a hypothesized proof the needed sign, not just the absolute value, is important.

With g=bar R/V (V=bar V or bar V+C_beta d_s constant floor) and G=g/b, one has exactly
    g'=g²+(N_U+F_U)/V,
    G'=b G²+(N_U+F_U)/(b V)-(b'/b)G.                   (94.6)
This displays where the local price enters. The full positive Hessian vs drift inequality of the old synchronous clock is NOT imported. In particular an O(1) integral of the unweighted-u vertical term from COL-88 alone is not the forcing price for (94.6), which has a factor 1/b. The variance comparison of COL-93 bypasses that issue for the entire omitted source.

### 94c. Finite all-source barrier using only genuine retained first-response matrices

Let phi_i^L denote the centered gauge-averaged label indicators of the actual full B_obs, modulo linear dependencies/constants if desired. These are functions of the true original path. Work with any finite linear span of them (the full span or a proved physical image; dropping directions without coverage invalid). For source U_L=sum_i q_i phi_i^L define true matrices:
    V(u)_{ij}=E Cov(phi_i^L,phi_j^L | tau,Z),
    R_l(tau)_{ij}=E[grad_l E(phi_i^L|tau,Z) dot grad_l E(phi_j^L|tau,Z)],
    R(u)=E_tau sum_l v_l R_l(tau),
    F(u)=E_tau sum_l v_l R_l(tau) sum_(e notin N_l) a_e.
They are finite true conditional covariance/response matrices; V,R positive, F signed. No Gaussian surrogate for the Wilson label law. Conditional path label adjoints need their actual Gram; rank and feasible measurement remain open. The unregularized V avoids inserting the unknown physical d_s as a matrix on label coefficients. On the true soft physical image, (93.6) supplies the final comparison. The same scalar argument works for a floor depending on the original physical source with the corresponding pulled-back quadratic forms.

Fix A>0 (can depend on a, but finite per cutoff), and choose real locally bounded multiplier lambda(u). A sufficient certificate for all retained sources is the Loewner inequality
    F + [A b+2D0/beta - b'/b] R
       <= lambda(u) [R-A b V].                        (94.7)
Here b'/b=(1-2theta/beta)/beta. The right side is a single constraint-multiplier quadratic form. It does NOT require F to be negative at early precision for every source; the threshold residual R-A b V may have either sign. The inequality is an actual finite matrix pencil feasibility test at each u, not a claim it is feasible. A proof on the complete physical image is sufficient; a failure of this stronger entire-label certificate might call for restriction to the actual image.

For a fixed nonconstant U in the tested space, insert (94.7) and the proved local price into (94.6):
    G' <= (bG+lambda)(G-A).                            (94.8)
Starting from (94.2), the integrating factor comparison on each compact interval shows G<=A everywhere: any finite starting u0 sufficiently negative has G(u0)<A, and the coefficient bG+lambda is locally integrable. This does not require negative damping away from the barrier when there is no error. Thus
    J_L=int_R b G du <= A beta.                       (94.9)
With A beta=log(1/(as))+O(1), (93.6) then yields the original physical gap. This is a concrete direct sufficient condition for the retained signed production on the new finite clock, with exact initial condition. It is not a numerical estimate of A. At the conventional SU(2) leading trajectory the critical A tends to 3pi²/11 if log s=o(beta); the subleading running and log s must still be kept. No proof of actual trajectory asserted. A bound below the critical slope on all continuum finite-energy sources would conflict with the intended nontrivial continuum spectrum; keep the proper candidate band or critical target.

For error accounting, suppose the RHS of (94.7) is enlarged by e(u)b V, e>=0. Then
    G' <= (bG+lambda)(G-A)+e(u).
For h=(G-A)_+, if on the excess region bG+lambda<=-gamma b with gamma>0,
    h'<=-gamma b h+e(u),
    J_L<=A beta+gamma^-1 int_R e(u) du.                (94.10)
The last follows by integration, h(-infty)=0, h>=0. Alternatively the actual positive Green kernel gives the price int e(v) [int_(u>=v) b(u) exp(int_v^u (bG+lambda))du] dv, when the initial excess is zero and the integrals converge; the damping condition is one sufficient uniform bound. Do not count e as O(1) without this kernel/damping budget. The physical time coordinate is theta in (0,beta); the proof does not replace the infinite-u interval by a finite time by fiat.

### 94d. Result of the attempted far attack

(94.3)–(94.7) remove the entire local signed part and turn the genuine far remainder into an all-source first-response matrix test. They do NOT prove a dimension-free bound on the actual far influence, nor feasibility of (94.7). The existing COL-90 weighted action density controls local magnetic/electric deficits, not the response-biased precision marginals in (94.5). The random-anchor auxiliary tangent coercivity does not bound these marginals either. We therefore cannot close the retained collective step. The following exact SU(2) seam-compatible negative control shows why a general estimate based only on gauge invariance, positive electric transfer, bounded signal and local signed cancellations cannot be the missing proof. A successful new inequality must use the actual local Wilson magnetic/Perron structure (or an equally specific original-law mechanism). This is a limitation of this attack, not a purported counterexample to Wilson.

## COL-95 — a genuine compact non-Abelian seam negative control and the actual original locality exclusion

### 95a. Continuous SU(2), strictly positive reversible seam, neutral collective mode

Upgrade the earlier logical common-flux control to a continuous compact SU(2) transfer with a genuine single-slice invariant source and the exact Gaussian seam. It is intentionally NOT the ordinary spatial Wilson action.

Choose n separated elementary spatial plaquettes with no shared link, e.g. bases spaced four lattice units in all three directions on tori with side divisible by four. Choose one private varied link in each, so no original plaquette contains two of those links. For each define chi_i(X)=Re U_(p_i), with product Haar mean zero and variance 1/4 (its ordered plaquette product is Haar). Fix 0<epsilon<1 and set
    F_±=prod_i (1±epsilon chi_i),
    phi_0=F_++F_->0.
These are gauge invariant and center-even. Let K_beta be the normalized genuine electric convolution kernel exp(beta X·Y) (one-link normalized). On linear quaternion coordinates its eigenvalue is k_beta=E tilted Haar q0 in (0,1) for beta>0. Because chi_i is multilinear in four independent links, including orthogonal conjugation of reversed links, K_beta chi_i=k_beta^4 chi_i. Product disjointness gives
    K_beta phi_0=prod_i(1+epsilon k_beta^4 chi_i)+prod_i(1-epsilon k_beta^4 chi_i).
Define the true positive pair proportional to phi_0(X) phi_0(Y) K_beta(X,Y). Its marginal pi_0=phi_0 K_beta phi_0/Z, and
    P_0 f=K_beta(phi_0 f)/(K_beta phi_0).
This is strictly positive reversible Markov, positive semidefinite in L²(pi_0) by unitary conjugation of K_beta by positive factors. One can choose M_0²=phi_0/(K_beta phi_0), psi_0=sqrt(phi_0 K_beta phi_0) up to a common normalization; then M_0 K_beta M_0 has Perron eigenvalue one and this stationary pair. The resulting M_0 is generally nonlocal. The Gaussian seam at beta exactly cancels the electric coupling as in actual Wilson, so its symmetric-arm clock and all general conditional covariance identities hold. It has the same link group, true vacuum subtraction and full compact continuous support.

Expose latent labels H_X,H_Y in {+1,-1} by the positive summands F_± on the respective slices. For one plaquette
    <1+epsilon chi,K(1+epsilon chi)>=1+B,
    <1+epsilon chi,K(1-epsilon chi)>=1-B,
    B=epsilon² k_beta^4/4.
The analogous two other overlaps agree by Haar symmetry. Thus the joint latent weights are (1+B)^n for matching labels and (1-B)^n for opposite labels, with common normalizer. Put q=(1-B)/(1+B)<1. The actual bounded single-slice source
    u(X)=(F_+-F_-)/(F_++F_-)
is E[H_X|X,Y]=E[H_X|X]. Given X,Y the latent labels are independent. It is centered by simultaneous sign flips of the one private link per plaquette in BOTH slices (electric invariant, F_± exchanged). Hence
    m=E u(X)u(Y)=E H_X H_Y=(1-q^n)/(1+q^n)>0.
Also m<=||u||²<=1. On the normalized physical source,
    d_1(u/||u||) <= (1-m)/m = 2q^n/(1-q^n).            (95.1)
Because k_beta is increasing in beta (variance derivative), for beta>=1 q<=q_1<1. Along n proportional to physical spatial volume in lattice units, e.g. n~a^-3 at fixed positive physical box and beta>=1, this upper is superpolynomially small. The source is gauge invariant, center-even, and not merely an arbitrary pair-dependent or unphysical Gaussian polynomial. It has the original electric seam but a nonlocal magnetic multiplier. This exact negative control shows that non-Abelian geometry and the seam plus group-blind conditional tools are insufficient to prove a positive physical lower without using the actual ordinary Wilson local action. It is not a counterexample to that theory. In particular we do not assert it satisfies the true original Wilson nearest-neighbor DLR action estimates COL-90–91.

### 95b. Actual Wilson Perron fixed point and a quantitative exclusion of this mechanism

For the genuine ordinary Wilson transfer T=M K_beta M and its actual top lambda, phi=M psi satisfies
    lambda phi(x)=M(x)^2 K_beta phi(x), M²=exp(-beta V_sp(x)).
For two separated coordinate changes A,B with no shared spatial plaquette, let x, x^A, x^B, x^AB be the four configurations. The original magnetic mixed difference cancels exactly. Define CR(f)=f(x)f(x^AB)/(f(x^A)f(x^B)). The genuine Perron fixed point gives the exact nonperturbative locality identity
    CR(phi)=CR(K_beta phi).                           (95.2)
No assumption about physical gap, perturbative locality of the vacuum, or small fields. This is an actual constraint that a hypothetical collective product-mixture vacuum must meet, beyond the generic electric seam.

For phi_0 above choose two separated plaquettes, their traces at the four configurations equal to all four sign choices ±1, all other chosen traces zero. These are legal unit-quaternion configurations since the chosen plaquettes have disjoint links, varying only one link per chosen plaquette; their signs can be changed independently. With x and x^AB the two same-sign choices,
    CR(phi_0)=((1+epsilon²)/(1-epsilon²))²,
    CR(K_beta phi_0)=((1+epsilon² k_beta^8)/(1-epsilon² k_beta^8))².
Thus the log locality discrepancy is
    D_CR=4[atanh(epsilon²)-atanh(epsilon² k_beta^8)]
         >=4epsilon²(1-k_beta^8)>0.                   (95.3)
The exact redundant-mixture amplitude cannot be the ordinary Wilson Perron amplitude on such a geometry. More quantitatively if the genuine phi were uniformly close in relative log density, i.e. for some constant c and all configurations |log(phi/phi_0)-c|<=eta, positivity of K gives the same log closeness for K phi/K phi_0. Each log cross ratio changes by at most 4 eta, so (95.2) implies
    eta >= (epsilon²/2)(1-k_beta^8).                   (95.4)
For beta>=1 this is at least epsilon² e^-1/(8 sqrt(pi) beta): the tilted Haar variable t=1-q0 has density proportional to sqrt(t(2-t)) exp(-beta t) on [0,2]. Its denominator is <=sqrt(pi/2) beta^-3/2. Its t-weighted numerator restricted to t in [1/(2beta),1/beta] is >=e^-1 (2beta)^-5/2. Hence 1-k_beta>=e^-1/(4 sqrt(pi) beta), and 1-k_beta^8>=1-k_beta. This is a rigorous original locality obstruction to this particular uniform relative-product-mixture approximation at o(1/beta) accuracy, even though the engineered seam has a soft mode. It is NOT an exclusion of arbitrary collective sources, approximate mixtures only on typical configurations, or a proof that genuine vacuum has no coexistence-type correlations. The bound is uniform-log, not a source-square bound. A proof requiring such an ansatz without establishing closeness would not be valid.

### 95c. Actual soft-source quasi-fixed point constraint

The genuine Perron equation also gives a concrete source-weighted stability question. For any bounded centered real invariant w with |epsilon w|<=1/2, let phi_±=phi(1±epsilon w). Since P w=K(phi w)/(K phi), the exact identity is
    log(phi_±/(K phi_±))-log(phi/(K phi))
       =log(1±epsilon w)-log(1±epsilon P w).
The difference has L²(pi) norm <=2epsilon ||(I-P)w||<=2epsilon sqrt(d_1(w)). Here Markov positivity preserves the bound on w; positive contraction gives (I-P)^2<=I-P. For a bounded physical soft source the two perturbed positive amplitudes therefore almost solve the same local magnetic fixed point in a true source norm. A uniform stability theorem at physical scale, distinguishing non-Abelian four-dimensional fluctuations and excluding genuine nearly fixed nonconstant ratios, would close the remaining gap. No such theorem is derived here; bounded normalization does not cover all arbitrary L² soft sequences without additional work. Do not silently use the uniform-log exclusion (95.4) on these L² quasi-solutions. It is an explicit original-action residual and an identified limit of the direct attempt, not a gap proof.

## 5. Numerical/exact control and next decision

Main check.mjs completed 22,277 exact rational/integer assertions, including 19,304 actual spatial plaquette incidence checks, genuine finite latent-seam long-arm algebra, regularized conditional variance, precision flux, signed mask and barrier algebra, finite surrogate of the mixture, and source multiplicative identity. The unregularized soft-branch counter was ZERO in the main suite (not counted as passed). Supplemental check-soft.mjs completed 410 assertions, including 22 targeted unregularized comparisons on near-reducible exact reversible chains and 239 finite noncommuting barrier pairings/125 damping comparisons. Total 22,687; the majority are geometry checks, not independent proofs. The actual continuous SU(2) electric eigenfunction and locality calculations are analytical, not approximated by the finite surrogate. No Wilson equilibrium computation, external theorem review, independent new Fable audit or Lean.

Critical-path change: the exact long-arm seam and whole-source variance comparison join GCCR and the clock at the SAME mesoscopic d_s. All omitted source orders can be ignored at the log-clock level up to a constant, without proving a new cross-Hessian comparison. The exact far-only signed matrix test (94.7) is the remaining collective inequality and has not been established. The explicit compact center-even nonlocal mixture and the genuine locality identity (95.2) identify a structural requirement on a nonperturbative attack. The direct attempt did not produce the required uniform far margin. Stop generic observation refinements and generic all-z susceptibility claims. Next target: establish the actual retained far matrix inequality or a direct original invariant BP/Schur lower using the genuine spatial local Perron action; attempt a source-relative stability result that is stronger than (95.4) and avoids uniform-log ansatz. Fable can independently audit (93–95) and challenge the far barrier/negative control; retain prior U(1)/5d shadows and actual matching/continuum obligations. No claim the Millennium problem is close to a completed proof merely because the remaining physical inequality has a precise form.
