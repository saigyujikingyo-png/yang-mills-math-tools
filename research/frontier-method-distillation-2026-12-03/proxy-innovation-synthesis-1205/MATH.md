# COL-42–44 — physical seam proxy, polynomial sum-channel price, disjoint colour ANOVA budget

2026-12-05 UTC. Fixed parent d274d565baad8126995d024dd9566eae695c81b5. Same original ordinary finite-space SU(2) Perron Wilson transfer, invariant sources, genuine stationary path and central Gaussian seam from COL-21. The new results below combine already existing PRE-02, COL-15 and COL-29 with a conditional Poincare/heat-flow comparison and a no-double-payment noise ANOVA. They do not prove the original COL-23 integral or the uniform continuum mass gap. No claim of worldwide priority. Real sources are used in displays; complex sources use Hermitian products or real/imaginary parts.

## 0. Freeze the actual physical source and restore the complete seam budget

Use X,Y adjacent original physical slices, S=X+Y, U=sqrt(beta) S+G, G standard independent Gaussian, beta>0. Write
    d=<w,(I-P)w>, h_w(U)=E[w(X)|U],
    f_w(S)=E[w(X)|S], F_w(S)=E_G h_w(sqrt(beta)S+G),
    ell=E Var(w(X)|S), E0=||f_w-F_w||²,
    N=E_S Var_G(h_w(sqrt(beta) S+G)).
The source w is centered in the actual Perron marginal pi. The Markov chain w(X)--S--U is exact and COL-21 gives E|w(X)-h_w(U)|²=d. Conditional variance expansion gives
    d=ell+E0+N.
COL-29 proves d/2<=ell<=d. In particular E0+N<=d/2, not two independent budgets each available at their upper bound. Also
    ||w(X)-F_w(S)||²=ell+E0=d-N,
    ||F_w||²=||h_w||²-N=||w||²-d-N>=||w||²-3d/2.
Centering is preserved. F_w is linear in w, smooth in the ambient sum coordinates and gauge invariant under simultaneous orthogonal link actions. At fixed finite volume its Gaussian Hermite expansion is well-defined for L² sources, as in PRE-02. For a multi-index alpha of Gaussian scalar coordinates,
    N=sum_(alpha != 0) beta^(-|alpha|)/alpha! E_S |partial^alpha F_w(S)|².
This is PRE-02's ordered tensor formula written in multi-index notation. The same covariance, not an independent approximation, will be spent on local sum-innovation below. All infinite sums are nonnegative and interpreted by increasing finite partial sums.

## COL-42 — original-law local polynomial price for the Gaussian sum channel

### Tilted unit S³ Poincare bound, all fields
For normalized tilted Haar exp(r t) on S³, t is the projection on the field axis and has density proportional to exp(r t)sqrt(1-t²) on (-1,1), with uniform conditional S² direction. Its negative log-density has second derivative (1+t²)/(1-t²)². One-dimensional Brascamp--Lieb gives the variance of the conditional angular mean bounded by its derivative energy with weight (1-t²)²/(1+t²)<=1-t². This last weight is precisely bounded by the intrinsic sphere's inverse axial metric; Jensen passes the derivative of the angular mean through the uniform direction law. The conditional S² variance is bounded by one half of its intrinsic unit-S² derivative energy, and the angular part of the S³ metric gives 1/(1-t²) times that energy. Combining the two terms gives
    Var(g)<=E||grad_(S³) g||².
There is no field-amplitude factor. Derive for smooth functions away from the null polar points and pass by approximation or use smooth sphere functions and the one-dimensional variance inequality directly. r=0 is allowed (arbitrary axis). This elementary bound is not claimed optimal.

### Exact original exterior and a two-projection price
Choose one spatial conflict colour I: no two active links occur in the same spatial plaquette. Given the two original neighboring outer slices and every central X,Y link outside I (call these actual labels B_I), the pair variables (X_e,Y_e), e in I, are independent. Each has positive density proportional to
    exp(beta x dot y+A_e dot x+B_e dot y)
relative to S³ x S³ Haar. The central complement S_(I^c) is known given B_I. No claim that the full sum law is product, or that conditioning only on S_(I^c) gives this product law.

Use the actual all-field adjacent-pair maximal-correlation-squared price c_e from COL-15, c_e>=1/(1+83 beta). Use a stronger already reviewed valid same-domain price if available, without assuming a stronger field hypothesis. The following new conclusion is conditional on that previously derived analytic lemma; it was reread this cycle, not independently cold-audited. On the centered L² joint pair space, projections onto functions of X and functions of Y have range angle with cosine rho_e<=sqrt(1-c_e). The norm of their sum is <=1+rho_e: the squared norm of the direct-sum addition map from their ranges has that bound by Cauchy and the angle. Therefore for arbitrary smooth joint g,
    (1-rho_e) Var(g)<= E Var(g|X)+E Var(g|Y)
                      <= E(||grad_x g||²+||grad_y g||²).
The last inequality is the tilted one-site result just proved, since conditioning on one site leaves an arbitrary linear field on the other. For g(x,y)=v(x+y), the two sphere gradients are orthogonal projections of the same ambient gradient, so
    Var(v(S_e)|B_I)<=C_e E||grad v(S_e)||²,
    C_e=2/(1-sqrt(1-c_e))<=4/c_e<=4(1+83 beta).
This is a Poincare bound on the Euclidean sum pushforward, for all smooth ambient test functions. It involves no lower bound on the actual full Wilson marginal Poincare constant.

### Gaussian channel and conservative/stronger local prices
For any input probability mu with Euclidean-gradient Poincare constant C>0 and independent Gaussian of variance t, its convolution mu_t satisfies C(mu_t)<=C+t by product variance decomposition, differentiation of the Gaussian average and the Gaussian variance bound. If g is centered bounded in L²(mu), write g_t=d[(g mu)*gamma_t]/d mu_t. Heat differentiation (both numerator and density solve generator Delta/2) and integration by parts give
    R(t)=||g_t||²_(mu_t), R'(t)=-E_(mu_t)||grad g_t||².
For compact input support, the smooth positive convolution and bounded g permit cutoffs at infinity. The general L² bound follows by bounded centered approximation and contraction. Integration from a positive time delta, using R(delta)<=||g||² and then delta->0, gives
    R(t)<=C/(C+t)||g||².
This is the classical heat-flow chi-square SDPI in our conventions. In the true local sum channel U_e=sqrt(beta)S_e+G_e, equivalent to variance 1/beta, the conditional expectation from centered input to centered output has squared operator norm <=
    q_e=beta C_e/(1+beta C_e)<1.
Its adjoint (centered output to centered input) has the same norm. Thus the erasure comparison price 1-q_e is at least
    1/[1+4 beta(1+83 beta)].
One may take q_e as the minimum with the valid generic COL-30 contraction bound 1-2Phi(-2sqrt(beta)). For numerical robustness keep a positive bound q_e in (0,1), exterior-measurable and independent of source. The polynomial improvement is at large beta; it need not be stronger at the current fixed simulation beta. The bound concerns a SUM channel under a true local conditional pair law, not the full correlated Gaussian observation. It is not an improvement to COL-15's original X->Y O(beta^-1) pair price. No full-space Poincare or auxiliary sampler gap imported.

## COL-43 — disjoint Gaussian variance budget pays unbounded conditional interaction prices

Fix a deterministic partition of spatial links into legal conflict colours I_c, c=1,...,q (q<=13 for ordinary periodic cubic side>=4). All Gaussian coordinates belonging to an edge go into its colour. For one colour and its actual exterior B=B_I, the noisy exterior S_(I^c) is obtained from a known sum and independent Gaussian G_(I^c). Define the output function
    h_B(u_I)=E_(G_(I^c)) h_w(u_I,sqrt(beta)S_(I^c)+G_(I^c)).
This is not a new conditional posterior source; h_w remains the original full-law posterior at the actual physical seam. Conditional on B the input S_I is a product of genuine local sum laws and U_I has a product output law. Let K_e denote the forward conditional expectation from input to output and K_e^* its adjoint. Then F_w(S) = (tensor_e K_e^*) h_B(S_I), with the exterior sum fixed. Centered and constant sectors are preserved by each channel. Decompose h_B and F_w into their exact conditional product Hoeffding/ANOVA components h_{B,J} and F_{B,J} indexed by J subset I. For the nonempty J,
    ||F_{B,J}||² <= q_J ||h_{B,J}||²,   q_J=prod_(e in J) q_e.
No enumeration or restriction on function complexity is required for the identity. In particular
    Q_I(F_w|B)=sum_(nonempty J subset I)(q_J^(-1)-1)||F_{B,J}||²
      <= sum_J (||h_{B,J}||²-||F_{B,J}||²)
      = E[Var_(G_I)(h_B(sqrt(beta)S_I+G_I))|B].
The empty sector cancels. This is stronger than charging bounded prices 1-q_J: the new sector price is exp(sum_e -log q_e)-1, which may grow without bound with joint degree. It is still a bound only on the special F_w, not on arbitrary sum sources.

**Do not multiply by the number of colours.** At fixed S consider h_w(sqrt(beta)S+G) as a function of independent G. Its centered projection onto functions of G_I is exactly the conditional exterior-noise average minus F_w. Such centered projections for disjoint I are orthogonal in L² of the same G. The true averaged right side above is
    N_I=E_S || E_G[h_w(sqrt(beta)S+G)|G_I]-F_w(S)||²_(G_I).
Since B only fixes actual exterior and S_(I^c), averaging over the actual pair and B gives precisely this N_I, not a product approximation to the full law. The unused term
    N_cross=N-sum_c N_(I_c)>=0
is the Gaussian ANOVA energy on supports meeting at least two colours. By PRE-02 it equals the sum of multi-index Hermite derivative energies for which the nonzero link indices meet at least two distinct colours. It can be truncated at any finite derivative order, retaining nonnegative lower terms. Thus
    Q(F_w)=sum_c E_B Q_(I_c)(F_w|B),
    Q(F_w)+N_cross<=N,
    d>=2[E0+Q(F_w)+N_cross].
This last comparison spends the exact COL-29 reserve once, and can retain the exact identity d=ell+E0+N. One must NOT add the entire PRE-02 Hermite energy again to Q; it already pays Q. This is a genuine same-source positive quadratic form in w: F_w and h_w are linear, the prices and conditioning labels are fixed independently of w, ANOVA projections are orthogonal and N_cross is a squared projection norm. It extends to any common mother table by polarization and fixed coefficient tests.

**Actual conditional operator for a bounded diagnostic.** Define R_(I,B) as independent coordinate resampling of S_e from the true conditional SUM marginal given B, retaining each with probability q_e. For conditional F_w, its half squared difference form is sum_J(1-q_J)||F_{B,J}||²<=Q_I. This can be read without enumerating sectors, via exact pair sampling per active edge and addition of their two unit quaternions. Do not pin all Y while sampling X; that would change the central pair law. Extrapolating to arbitrary stronger masks may cost additional factors. The unbounded price can be tested by finite sector truncation or by bounded multipliers known pointwise below q_J^-1-1. This is not a new continuous exact implementation of the pair sampler; COL-16 is a candidate local integrator.

**Necessary constraints on an actual soft sequence.** If ||w||=1 and d=o(a), then ||F_w||²>=1-3d/2, and
    E0+Q(F_w)+N_cross=o(a).
For uniform q_*=beta C_*/(1+beta C_*), C_*=4(1+83 beta) (or larger q_* dominating all chosen q_e), Bernoulli's inequality gives q_J^-1-1 >= |J|/(beta C_*). Hence
    sum_c E_B sum_J |J| ||F_{B,J}||² <= beta C_* d/2.
For k>=1,
    sum_c E_B sum_(|J|>=k) ||F_{B,J}||²
       <= d/[2(q_*^-k-1)].
With beta=O(log(1/a)) a soft sequence has its total conditional interaction-degree first moment o(a beta²), not just a per-link estimate. Cross-colour Hermite energies are paid by the complementary N_cross. This imposes simultaneous constraints on a SINGLE almost-unit source proxy. It does not rule out a spatially spread-out low-energy state. The unweighted sum of colour variances would need a lower of order a beta² for this conservative local pricing to suffice, not a constant lower imposed without physical calibration.

**Transfer back to f or w only with error.** Each bounded sum mask form is a positive contraction on the actual pair L². For B_f=sum_c mask form(f_w) and B_F similarly, direct-sum triangle gives sqrt(B_f)<=sqrt(B_F)+sqrt(q E0). Since B_F<=N and E0+N<=d/2, B_f<=(q+1)d/2. This is an optional error-priced transfer; do not pretend f_w=F_w. Use w(X)-F_w(S) budget d-N if comparing to a genuine pair-law form on w(X), and keep the extra constant. The primary source proxy form avoids this loss.

## COL-44 — concentrate the physical proof and measurement on one common certificate

Retain the original COL-23 target int K_w<=log(1/a)-beta/4+C as an independent, still-open sufficient route; it is not established or silently replaced. The primary common target across all branches is a uniform relative actual physical loss, with true phase and full-source coverage.

Let L_X be any *previously proved* original central marginal heterogeneous mask form from PR #1 with 0<=L_X<=I-P². Then 0<=L_X/2<=I-P because P is a positive contraction. Define L_F on physical w by
    <w,L_F w>=2[Q(F_w)+N_cross^{trunc}(w)]
or use its bounded/priced-mask diagnostic lower version. For any fixed truncation (or full N_cross) the result above gives 0<=L_F<=I-P. If using full Q the comparison with d also proves that the form is bounded on the physical L² space even though its individual price multipliers can grow. A fixed convex combination, e.g.
    L_*=theta L_X/2+(1-theta)L_F,  0<=theta<=1,
is one admissible physical lower operator. It is crucial to take a convex combination, NOT a free sum of two costs each already charged to physical loss. Freeze theta, masks, cutoffs, sources and phase for a common certificate. Coefficients may be optimized in a separate valid joint Loewner event, not chosen differently for each frozen source direction. The exact physical loss may instead be measured via a direct coarse-time ratio as in COL-17, with its own scale and trace errors. It is not automatically a certificate for L_*.

For an actual vacuum-orthogonal mother table W and common late depth N_phys, W_N=P^N_phys W, G_N=W_N^*W_N, the target is now explicitly
    W_N^* L_* W_N >= kappa a G_N
with kappa>0 uniform in the relevant box, cutoff, source directions and depth. A proxy-norm alternative is to show Q+N_cross^trunc >= kappa a ||F_w||² on the actual propagated table: d>=2 kappa a(||w||²-3d/2) implies d>= [2 kappa a/(1+3 kappa a)]||w||². No claim of either uniform lower this cycle.

If the first full Gram certificate holds, then for each frozen coefficient w the spectral moments m_k=<w,P^k w> have nondecreasing consecutive ratios, by log convexity. The late bound m_(2N+1)/m_(2N)<=1-kappa a implies m_j<=m_0(1-kappa a)^j for j<=2N+1. On an actual matched source spectrum mu_a, the mass of energy <=E<kappa is <=exp[-(kappa-E)a(2N+1)], hence vanishes if physical late depth diverges. The conclusion remains on that source's cyclic spectrum. Continuum theory existence, phase, norm/spectral matching, box control and dense/full physical coverage are separate necessary work; no blanket continuum gap claim from finite source tables.

### One measurement contract, not a new family of disconnected tests
For one frozen real Wilson mother table record simultaneously G_N, direct L_X, bounded L_F proxy mask, and if feasible the actual physical coarse ratio, all on the same physical source, time and normalization. Conditional on the same central physical S, h_w requires the true Gaussian posterior; if w=P^N W, independent conditionally re-evaluated future arms are needed to estimate its conditional mean. F_w requires integration of Gaussian G given S. Independent worlds for products of conditional means prevent squaring finite Monte Carlo estimates and producing an upward-biased lower certificate. Local colour resampling uses the genuine conditional double-pair marginal. Outer endpoint, actual phase, thermal matching, finite sampler and cross-Gram errors remain explicitly relative to G_N. Full N_cross or high-order priced sectors can be expensive; start with bounded masks and fixed-order cross terms, not unvalidated extrapolation.

This cycle deliberately puts the full-hidden score double residual of COL-41 off the critical path unless an estimate on it supplies a calibrated lower on the same master form or the original COL-23 integral. Solving that residual alone has not been shown sufficient. Do not discard the prior theorem; retain it as supporting machinery.

## Negative control and scope of exact checks

The finite checker uses arbitrary full-support correlated positive binary ring priors (two independent conditional colours, not global product) and independent binary symmetric noise. Exact rational arithmetic verifies conditional-product factorizations, true local correlation coefficients, input/output ANOVA, the stronger priced sector inequality, disjoint noise ANOVA, proxy norm/loss identities and an error-priced transfer. The actual Wilson one-site, pair Poincare and Gaussian heat-flow statements are analytic derivations, not proved by these finite checks.

An explicit negative model uses a four-site binary ring with weight b for each matching bond and 1 for each mismatch; b grows. Let output h be mean sign and noise flip probability 1/9, so F=(7/9) times the mean input sign. All states have positive probability for finite b, conditional colours factorize and the conservative uniform channel cap is (7/9)^2. Nonuniform input probability <=7/b²; conditional colour variance of F is bounded above by the squared error of predicting F by a complement spin, at most 4 times that probability. Cross-colour output-noise ANOVA is zero for this additive h. Thus the conservative uniform priced local form divided by the proxy variance tends to zero even though the proxy variance tends to (7/9)^2. The exact reported ratios for b=2,4,8,16,32 are approximately .261224, .076831, .020094, .005082, .001274. This is a control against deducing global innovation from a conditional-product/local-channel comparison; h here is an arbitrary channel output function and the model is NOT an actual Yang--Mills physical transfer counterexample. Keep the earlier constrained gauge model and massive/massless Gaussian controls for actual physical-spectrum inference checks.

Actual finite checker: 3065 exact rational/integer checks passed. Its final displayed decimal countermodel ratios are conversions of rational outputs; the mathematical controls do not rely on floating point (apart from a redundant ratio trend display assertion). No new Wilson production or late-state data, no independent proof audit, no Lean execution, no private model weights or delegated computation. The 3065 are arithmetic checks, not progress metrics for the mass gap. The remaining physical lower, original COL-23 upper, continuum matching and coverage are explicitly open.
