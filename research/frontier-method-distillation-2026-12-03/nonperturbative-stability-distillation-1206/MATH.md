# COL-96–98: Positive soft-state witnesses, true Wilson boundary stability, and twisted zero-mode calibration

2026-12-06 UTC. Parent af79bd67eb39374268cf7175b789b1804537ee3f, Fable latest verified 189a7a0fd10281102aae72adf588affe071018b5, parallel PR #1 head 128b02f6eb548897ac61da12434bedba21ef8d37. Read actual parent COL-93–95 proof, and previous COL-90–92 review/contract. This round targets genuine nonperturbative stability; no new generic coarse observation, claimed solution, independent review, Wilson equilibrium run or Lean run. Literature and actual selected proof readings are recorded separately.

## COL-96. All-source positive quasi-vacuum and source-weighted local-action residual

On the genuine finite ordinary SU(2) Wilson stationary path let P be the positive self-adjoint reversible contraction, pi its actual invariant spatial-slice probability, and d_k(f)=<f,(I-P^k)f>=(1/2) E |f(X_0)-f(X_k)|². Centered real sources suffice for gap tests (split complex ones into real and imaginary parts). Take ||w||_pi=1, E_pi w=0, d=d_1(w). Use any median m of w. Each of (w-m)_+, (m-w)_+ has positive support of probability at most 1/2, and their squared norms sum to E(w-m)²=1+m². Choose the one with larger norm and normalize it, calling it f. Thus f>=0, ||f||=1, E f<=1/sqrt(2), and d_k(f)<=2d_k(w)<=2k d, using the 1-Lipschitz positive/negative part maps and positivity of P. No uniform bound or ansatz for w is required. In particular f is a true gauge-invariant source.

For integer ell>=1 let n_ell=||P^ell f||², h=P^ell f/sqrt(n_ell). Positivity of kernel makes h strictly positive, bounded and continuous at fixed finite cutoff (no uniform bound asserted). The spectral inequality 1-x^(2ell)<=2ell(1-x) gives n_ell>=1-4ell d. Hence E h=E f/sqrt(n_ell)<=1/sqrt(2 n_ell). Moreover x^(2ell)(1-x)<=1/(2ell+1) for x in [0,1], by (2ell+1)x^(2ell)<=sum_(j=0)^(2ell) x^j. Therefore
    ||(I-P)h||² <= 2d/[(2ell+1)n_ell].                 (96.1)
The actual ordinary Wilson Perron amplitude satisfies lambda phi=M² K_beta phi, with M²=exp(-beta V_sp), normalized positive electric K, and P g=K(phi g)/(K phi). Define phi_h=phi h and M_h²=M² h/(Ph). Then exactly
    lambda phi_h=M_h² K_beta phi_h.
This is the true inverse fixed-point equation, and positivity makes lambda the Perron eigenvalue for M_h K M_h at fixed cutoff. M_h is NOT asserted local. Under the original source-square law pi_src=h² pi,
    E_pi_src |1-sqrt(M²/M_h²)|²
      = ||h-sqrt(h Ph)||²_pi <= ||h-Ph||²_pi.           (96.2)
For positive x,y, |x-sqrt(xy)|=sqrt(x)|x-y|/(sqrt(x)+sqrt(y))<=|x-y|. The actual modified vacuum probability for M_h is instead h Ph pi/<h,Ph>; do not identify it with h² pi. Its TV distance to h² pi also tends to zero with ||h-Ph||, by Cauchy-Schwarz and normalization; no such assertion about uniform relative density is made.

For t>0 the probability under pi_src of |log(M_h²/M²)|>t is at most the right side of (96.2) divided by (1-exp(-t/2))². If d=o(a) and ell~h_phys/a with h_phys fixed positive, n_ell->1, (96.1) is o(a²), and log(M_h²/M²)/a->0 in pi_src probability. Meanwhile the Hellinger affinity of pi_src and pi is E h<=1/sqrt(2 n_ell), so TV>=1-1/sqrt(2 n_ell). Thus an arbitrary physical soft sequence would furnish positive near-vacua distinguished from the actual vacuum, with an exceptionally small source-relative multiplicative residual in the genuine Wilson local Perron equation.

This is a stability *target*, not a proof of stability. Source-relative convergence of the perturbation does not imply that it is local, uniformly small, or harmless under another source law. A stability theorem must use the actual four-dimensional Wilson interaction and rule out these witnesses; cannot merely assume a preexisting physical gap or invoke fixed-point uniqueness at each finite box. Low-temperature coexistence demonstrates why purely local Perron structure and finite-volume uniqueness are insufficient. See COL-95 for the separate nonlocal continuous SU(2) countermodel.

## COL-97. A boundary-only witness on the true ordinary Wilson slab

Use f above (before smoothing). Let mu be the genuine stationary path law on [-m,m]. Write B for the full unpruned COL-91/93 finite observation with source X_0, translated in time, contained strictly between endpoints; take m>=s+2. Thus
    E Var(f(X_0)|B) <= C_beta d_s(f)
with C_beta<=2 eventually on the actual matched family from COL-91, and s=4Bk+1; constants extend since conditional expectations preserve 1. Use the exact full Q, not the pruned observation with additive epsilon. Define two probabilities
    nu_src = f(X_0)^2 mu,
    nu_bd = f(X_-m)f(X_m) mu/c,
    c=<f,P^(2m)f>=1-d_(2m)(f)>0.
The positivity of P's kernel and f not identically zero ensures c>0. nu_bd has EXACTLY the original conditional Wilson path law in the interior given its endpoint slices, since only endpoint weights change. Endpoint values where its marginal vanishes require no comparison. This does not replace the vacuum measure by a finite periodic thermal law or modify any bulk plaquette.

Writing f_t=f(X_t), use
    |f_0²-f_-m f_m| <= f_0 |f_0-f_m|+ f_m |f_0-f_-m|.
Each product has expectation <=sqrt(2d_m(f)) by stationarity, Cauchy-Schwarz and norm 1. Normalizing the boundary law adds at most (1-c)/2 in TV. Thus (TV=half L1)
    TV(nu_src,nu_bd) <= sqrt(2d_m(f)) + d_(2m)(f)/2
                    <= sqrt(2d_m(f)) + d_m(f).         (97.1)
For the B marginal, its affinity with mu^B is
    Aff(nu_src^B,mu^B)=E_mu sqrt(E[f_0²|B])
        <= E f + sqrt(E Var(f_0|B))
        <= 1/sqrt(2)+sqrt(C_beta d_s(f)).
Here sqrt(a²+b)<=a+sqrt(b) for a>=0; use the true observation, including its actual gauge projection when interpreted as a physical operator. TV>=1-affinity and marginal TV contraction give
    TV(nu_bd^B,mu^B) >= 1-1/sqrt(2) -sqrt(C_beta d_s(f))
                             -sqrt(2d_m(f))-d_m(f).     (97.2)
For d=o(a), m~h_phys/a, s<=m and C_beta<=2, the RHS tends to 1-1/sqrt(2). This is a necessary boundary memory witness on the genuine local Wilson system, not an all-exterior worst-case claim.

Quantitative sufficiency: choose an actual family of such slabs, m>=s+2, am<=h_* finite and positive (eventually), with the same original lattice and phase as our vacuum. Suppose for EVERY gauge-invariant nonnegative normalized f with E_pi f<=1/sqrt(2) and c>=1/2 one can prove the true boundary-tilted label TV<=1/8. Then every centered normalized physical w has
    d_1(w)>1/(1024 m), hence d_1(w)/a>1/(1024 h_*).
Indeed if x=m d<=1/1024, our median construction has d_s(f)<=2x and d_m(f)<=2x, c>=1-4x>=1/2. The RHS in (97.2) is >=1-1/sqrt(2)-4sqrt(x)-2x>1/8. Contradiction. This suffices for a uniform finite-lattice physical mass lower with proper volume/phase/scale quantifiers. It is not a proved boundary mixing bound. Neither local weak convergence, uniqueness of a thermodynamic Gibbs state alone, control of a handful of Wilson loops, nor typical unweighted boundary mixing suffices for this entire growing B. Need a source-weighted bound uniform over the normalized boundary witness class.

For the intended infinite-volume problem the lower must survive all required spatial volumes, not only one fixed physical box. A continuum transfer requires dense matched approximants and convergence as specified in the assessed Wilson construction or separately proved. This new route targets the same original collective positivity as the COL-92 retained Schur test and COL-94 signed far score; no need to prove three separate mass gaps.

## COL-98. Explicit non-Abelian twist calibration, and its limitation

New paper Tatsuhiro Misumi, arXiv:2612.00849v1 (2026-12-01), https://arxiv.org/abs/2612.00849, https://arxiv.org/html/2612.00849v1 . Read abstract and selected HTML sections III.3 and IV.1 on scope and Wilson large-field inequalities. The author reports a weak-coupling mass gap and dynamical binding of two charged torelons in pure Wilson SU(2) on R² x T² with one unit of magnetic 't Hooft flux and fixed compact lattice side N. These claims are not independently audited here. The paper explicitly distinguishes fixed N from the required joint N->infty, coupling/continuum matching and reconstruction. Do not cite it as a solution of the ordinary four-dimensional problem.

Independently reproduce kinematical part: choose Omega_1=i, Omega_2=j, anticommuting unit quaternions. Their adjoint rotations diag(1,-1,-1) and diag(-1,1,-1) commute and have no common fixed nonzero vector. Each of three colors is antiperiodic in at least one compact direction. In the twisted tangent Laplacian, antiperiodic Fourier momenta (2k+1)pi/N yield
    -Delta_tw >= 4 sin²(pi/(2N)) I.
The normalized free nearest-time quadratic transfer obeys 2cosh(omega)=2+lambda_sp, so bottom omega_0=2asinh(sin(pi/(2N))). N omega_0->pi and omega_0/a~pi/L, L=aN. Hence this positive kinetic floor by itself vanishes on decompactification. In ordinary flat periodic SU(2) the torus holonomies commute and share an adjoint invariant axis. One must not transplant a flux-enforced zero-mode exclusion into the ordinary zero-flux theory without an actual transfer inequality.

Prepare a positive-control test for random-holonomy GCCR: reproduce the genuine twisted large-field bound, retain all constants' N dependence, separate center-charged sectors and neutral interaction binding, and compare the boundary ensemble as N grows. A proof of a lower binding energy or of the gap for one N does not establish the ordinary uniform physical mass. In particular a transfer comparing only local expectations across twist removal is not enough to pay a full physical spectrum. No new nonperturbative comparison between ordinary and twisted theory in this packet.

## Checks

check.mjs actually executed in JS: 2546 exact rational assertions, including 24 nearly reducible finite-chain soft-witness cases; counts are in CHECKS.json. The Markov tests use symmetric positive finite mixture kernels of identity, pair-block and constant projections. The B-marginal toy tests read the central state exactly; they do not verify COL-91 for Wilson or simulate full coarse labels. Algebra of square-root residual is checked on rational squares, and the antiperiodic path inequality 4/N² by exact rationals. These checks are synthetic controls, not external proof verification or original Wilson production. Analytical claims above are proved separately. No mass gap or continuum uniqueness established.